"""Enumerate, certify and verify the remaining C5-double phase classes.

Enumeration independently reproduces the C++ phase counts. Certification is
resumable, with one gzip JSON record per phase and no numerical exclusions.
"""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import time
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

from c5_double_census import matrix
from event30_c5_general_phases import enumerate_phases
from event30_c5_phases import graph_edges, factor_certificate, NumericalWorker
from overnight30_fast_dual import verify_certificate as verify_dual
from overnight30_screen import verify_certificate as verify_graph


def simple_proof(edges):
    """Only the length-three merge test; no numerical or dimension-only cut."""
    adj = [set() for _ in range(30)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    for k in range(3):
        for u in range(10*k, 10*k+10):
            for v in range(u+1, 10*k+10):
                if not any(adj[a] & adj[v] for a in adj[u]):
                    graph = {'n': 30, 'parts': [list(range(10*j, 10*j+10)) for j in range(3)],
                             'edges': [list(e) for e in edges]}
                    # Use the project's canonical certificate envelope.
                    from overnight30_screen import certificate
                    return certificate(graph, 'same_context_merge', vertices=[u, v])
    return None


def enumerate_all(args):
    counts = [json.loads(line) for line in args.counts.read_text().splitlines()]
    result, total = [], 0
    for i, row in enumerate(counts):
        reps, coverage = enumerate_phases(matrix(tuple(map(int, row['key']))))
        assert coverage['normal_triangle_free_assignments'] == row['triangle_free_assignments']
        assert coverage['gauge_phase_assignments'] == row['gauge_assignments']
        result.append({'key': row['key'], 'coverage': coverage, 'representatives': reps})
        total += len(reps)
        if (i+1) % 50 == 0:
            print(json.dumps({'quotients': i+1, 'representatives': total}), flush=True)
    args.output.write_bytes(gzip.compress(json.dumps(result, separators=(',', ':')).encode(), mtime=0))
    print(json.dumps({'quotients': len(result), 'representatives': total, 'all_cpp_counts_match': True}))


def all_phases(path):
    rows = json.loads(gzip.decompress(path.read_bytes()))
    return [(row['key'], masks) for row in rows for masks in row['representatives']]


def certify(args):
    # Fail once in the parent if the numerical environment is incomplete.
    import cvxpy
    phases = all_phases(args.phases)
    args.output.mkdir(parents=True, exist_ok=True)
    journal = args.output/'proofs.jsonl.gz'
    done, counts, best = set(), Counter(), None
    if journal.exists():
        with gzip.open(journal, 'rt') as stream:
            for line in stream:
                row = json.loads(line)
                done.add(row['index']); counts[row['kind']] += 1
                if 'theta_numeric' in row and (best is None or row['theta_numeric'] > best['theta_numeric']):
                    best = {k: row[k] for k in ('index', 'key', 'masks', 'theta_numeric')}
    worker, started = NumericalWorker(), time.monotonic()
    pending = []
    try:
        with gzip.open(journal, 'at', compresslevel=6) as stream:
            for index, (key, masks) in enumerate(phases):
                if not args.start <= index < args.stop:
                    continue
                if index in done:
                    continue
                if time.monotonic()-started >= args.seconds:
                    break
                edges = graph_edges(masks)
                proof = simple_proof(edges)
                numeric = None
                if proof:
                    verify_graph(proof)
                    kind = 'merge'
                else:
                    numeric = worker.call('reduced', edges, min(10, args.seconds-(time.monotonic()-started)))
                    proof = factor_certificate(edges, numeric)
                    if proof is None:
                        numeric = worker.call('full_dual', edges, min(10, args.seconds-(time.monotonic()-started)))
                        proof = factor_certificate(edges, numeric)
                    if proof is None:
                        pending.append({'index': index, 'key': key, 'masks': masks,
                                        'theta_numeric': numeric.get('theta_numeric'), 'error': numeric.get('error')})
                        continue
                    verify_dual(proof)
                    kind = 'dual'
                row = {'index': index, 'key': key, 'masks': masks, 'kind': kind, 'certificate': proof}
                if numeric and 'theta_numeric' in numeric:
                    row['theta_numeric'] = numeric['theta_numeric']
                    if best is None or row['theta_numeric'] > best['theta_numeric']:
                        best = {k: row[k] for k in ('index', 'key', 'masks', 'theta_numeric')}
                stream.write(json.dumps(row, separators=(',', ':'))+'\n')
                done.add(index); counts[kind] += 1
                if len(done) % 100 == 0:
                    stream.flush()
                    print(json.dumps({'certified': len(done), 'total': len(phases), 'kinds': dict(counts),
                                      'seconds': round(time.monotonic()-started, 1), 'best': best}), flush=True)
    finally:
        worker.stop()
    summary = {'certified': len(done), 'total': len(phases), 'proof_counts': dict(counts),
               'complete': len(done) == len(phases), 'best_numeric': best, 'pending_attempts': pending,
               'range': [args.start, min(args.stop, len(phases))]}
    (args.output/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(json.dumps({k: v for k, v in summary.items() if k != 'pending_attempts'}))


def verify(args):
    phases = all_phases(args.phases)
    seen, counts, worst = set(), Counter(), None
    paths = [args.output/'proofs.jsonl.gz'] if (args.output/'proofs.jsonl.gz').exists() else sorted((args.output/'proofs').glob('*.jsonl.gz'))
    assert paths
    def records():
        for path in paths:
            with gzip.open(path, 'rt') as stream:
                for line in stream:
                    yield json.loads(line)
    for row in records():
        i = row['index']
        assert type(i) is int and 0 <= i < len(phases) and i not in seen
        assert (row['key'], row['masks']) == phases[i]
        edges = [list(e) for e in graph_edges(row['masks'])]
        proof = row['certificate']
        if row['kind'] == 'dual':
            assert proof['n'] == 30 and proof['edges'] == edges
            upper = verify_dual(proof)
            worst = upper if worst is None else max(worst, upper)
        else:
            assert row['kind'] == 'merge' and proof['method'] == 'same_context_merge'
            assert proof['graph']['edges'] == edges
            verify_graph(proof)
        counts[row['kind']] += 1
        seen.add(i)
    summary = json.loads((args.output/'summary.json').read_text())
    assert summary['certified'] == len(seen) and summary['total'] == len(phases)
    assert summary['proof_counts'] == dict(counts)
    assert summary['complete'] == (len(seen) == len(phases))
    print(json.dumps({'verified': len(seen), 'complete': len(seen) == len(phases), 'worst_exact_upper': str(worst)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('enumerate')
    p.add_argument('counts', type=Path); p.add_argument('output', type=Path)
    for name in ('certify', 'verify'):
        p = sub.add_parser(name)
        p.add_argument('phases', type=Path); p.add_argument('output', type=Path)
        if name == 'certify':
            p.add_argument('--seconds', type=float, default=600)
            p.add_argument('--start', type=int, default=0)
            p.add_argument('--stop', type=int, default=10**9)
    args = parser.parse_args()
    {'enumerate': enumerate_all, 'certify': certify, 'verify': verify}[args.command](args)


if __name__ == '__main__':
    main()
