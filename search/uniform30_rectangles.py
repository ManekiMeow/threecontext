"""Enumerate uniform d=19 completions of a fixed cubic A--B support.

C-events are distinct empty rectangles, selected without event labels. This
removes the C-context permutation redundancy. All nonzero overlaps remain
free complex numbers. Exhaustion needs a separately checked DRAT proof.
"""
import argparse
from collections import Counter
import gzip
import itertools
import json
import os
from pathlib import Path
import resource
import time
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

from uniform30_enumeration import TYPES, PARTS, check_structure


def rectangles(ab, saturated_cover=True, require_connected=True):
    adj = [set() for _ in range(20)]
    for a, b in ab:
        assert 0 <= a < 10 <= b < 20
        adj[a].add(b); adj[b].add(a)
    assert all(len(row) == 3 for row in adj)
    reached, todo = {0}, [0]
    while todo:
        u = todo.pop()
        for v in adj[u]-reached: reached.add(v); todo.append(v)
    assert not require_connected or len(reached) == 20, 'Disconnected A-B support is already excluded in dimension 19'
    result = []
    for k, l in TYPES:
        for s in itertools.combinations(range(10), k):
            nb = set().union(*(adj[a] for a in s))
            for t in itertools.combinations(sorted(set(range(10, 20))-nb), l):
                na = set().union(*(adj[b] for b in t))
                required = 10 if saturated_cover and (k,l) in ((2,4),(4,2),(4,4)) else 9
                if k+len(na) >= required and l+len(nb) >= required:
                    result.append((tuple(s), tuple(t)))
    return result, adj


def build(ab, saturated_cover=True, require_connected=True):
    from pysat.card import CardEnc, EncType
    from pysat.formula import IDPool
    rr, adj = rectangles(ab, saturated_cover=saturated_cover, require_connected=require_connected)
    pool = IDPool(start_from=len(rr)+1)
    clauses = []
    sets = [set(s+t) for s, t in rr]
    def atmost(lits, bound, condition=None):
        if len(lits) <= bound: return
        enc = CardEnc.atmost(lits, bound, vpool=pool, encoding=EncType.seqcounter)
        clauses.extend(([-condition]+c if condition else c) for c in enc.clauses)
    def atleast(lits, bound):
        if len(lits) < bound: clauses.append([]); return
        clauses.extend(CardEnc.atleast(lits, bound, vpool=pool, encoding=EncType.seqcounter).clauses)
    ids = list(range(1, len(rr)+1))
    atleast(ids, 10); atmost(ids, 10)
    for a in range(20):
        incident = [i+1 for i, s in enumerate(sets) if a in s]
        atleast(incident, 3); atmost(incident, 4)
        missed = [i+1 for i, s in enumerate(sets) if a not in s and not adj[a] & s]
        atmost(missed, 1)
    saturated = {i for i, (s, t) in enumerate(rr) if (len(s), len(t)) in ((2,4),(4,2),(4,4))}
    atmost([i+1 for i, (s,t) in enumerate(rr) if min(len(s),len(t)) == 2], 3)
    atmost([i+1 for i, (s,t) in enumerate(rr) if len(s) == len(t) == 4], 1)
    for i, j in itertools.combinations(range(len(rr)), 2):
        s, t = map(set, rr[i]); u, v = map(set, rr[j])
        # The two selected C-events must have a length-three path.
        compatible = any(adj[a] & v for a in s) or any(adj[a] & t for a in u)
        if i in saturated and j in saturated:
            kind = (len(s), len(t)); other = (len(u), len(v))
            compatible &= kind == other and kind in ((2,4),(4,2))
            if kind == other == (2,4): compatible &= len(s & u) == 0 and len(t & v) == 2
            if kind == other == (4,2): compatible &= len(s & u) == 2 and len(t & v) == 0
        if not compatible: clauses.append([-i-1, -j-1])
    for i, s in enumerate(sets):
        disjoint = [j+1 for j, t in enumerate(sets) if i != j and not s & t]
        atmost(disjoint, 1, condition=i+1)
    covering = {}
    for a, b in itertools.combinations(range(20), 2):
        if b in adj[a] or adj[a] & adj[b]:
            covering[a, b] = None
        else:
            covering[a, b] = [i+1 for i, s in enumerate(sets) if a in s and b in s]
    for a in range(20):
        for part in (range(10), range(10,20)):
            missing = [covering[tuple(sorted((a,b)))] for b in part if b != a
                       and covering[tuple(sorted((a,b)))] is not None]
            for x, y in itertools.combinations(missing, 2): clauses.append(sorted(set(x+y)))
    for part in (range(10), range(10,20)):
        for a, b in itertools.combinations(part, 2):
            clauses.append([i+1 for i, s in enumerate(sets)
                            if (a in s and adj[b] & s) or (b in s and adj[a] & s)])
    return rr, clauses, pool.top


def graph_edges(ab, rr, selected):
    return sorted([tuple(e) for e in ab]+[(a, 20+j) for j, i in enumerate(selected) for a in rr[i][0]+rr[i][1]])


def validate(edges, saturated_cover=False):
    """Reuse the independently formulated event-graph checks after relabeling."""
    adj = [set() for _ in range(30)]
    for u,v in edges: adj[u].add(v); adj[v].add(u)
    ds = [tuple(len(adj[u] & set(PARTS[k])) for k in range(3) if k != u//10) for u in range(30)]
    assert all(t in TYPES for t in ds)
    parts = [sorted(part, key=lambda u: TYPES.index(ds[u])) for part in PARTS]
    profile = [[sum(ds[u] == t for u in part) for t in TYPES] for part in parts]
    for a,b,c,d,e,f in profile:
        assert not a*d and not f*(a+d) and a+d <= 3 and f <= 1
    inv = {u:i for i,u in enumerate(sum(parts, []))}
    normalized = sorted(tuple(sorted((inv[u],inv[v]))) for u,v in edges)
    check_structure(profile, normalized, lex=False, saturated_cover=saturated_cover)


def run(args):
    from pysat.solvers import Glucose42
    from event30_c5_phases import NumericalWorker, factor_certificate
    from overnight30_fast_dual import verify_certificate
    from uniform30_enumeration import structural_cut
    source = json.loads(args.source.read_text())
    ab = sorted(tuple(e) for e in source['edges'] if e[1] < 20)
    folder = args.output; folder.mkdir(parents=True, exist_ok=True)
    if (folder/'summary.json').exists(): raise ValueError('Use a fresh output directory')
    started = time.monotonic()
    dimension19 = not args.all_dimensions
    rr, clauses, variables = build(ab, require_connected=dimension19)
    initial = len(clauses)
    solver = Glucose42(bootstrap_with=clauses, with_proof=True)
    worker = NumericalWorker(); counts = Counter(); records = []; exhausted = False; pending = []
    try:
        while time.monotonic()-started < args.seconds:
            solver.conf_budget(3000)
            answer = solver.solve_limited()
            if answer is None: counts['sat_budget_yields'] += 1; continue
            if not answer: exhausted = True; break
            counts['models'] += 1
            mdl = set(solver.get_model())
            selected = [i for i in range(len(rr)) if i+1 in mdl]
            assert len(selected) == 10
            edges = graph_edges(ab, rr, selected); validate(edges, saturated_cover=True)
            cut = structural_cut(edges, dimension19=dimension19)
            if cut:
                _, witness = cut
                clause = [-i-1 for i in selected]
                if witness['kind'] == 'uniform_independent11':
                    clause = [-selected[v-20]-1 for v in witness['subset'] if v >= 20]
                elif witness['kind'] == 'connectivity_d19':
                    k, l = witness['pair']; assert l == 2
                    subset = {v for v in witness['subset'] if v//10 == k}
                    clause = [i+1 for i,r in enumerate(rr) if set(r[k]) & subset and set(r[k])-subset]
                counts[witness['kind']] += 1
                record = {'selected': selected, 'clause': clause, 'witness': witness}
            else:
                remaining = args.seconds-(time.monotonic()-started)
                numeric = worker.call('full_dual', edges, min(10, remaining))
                proof = factor_certificate(edges, numeric)
                if proof is None:
                    pending.append({'selected': selected, 'error': numeric.get('error'),
                                    'upper_numeric': numeric.get('theta_dual_upper_numeric')}); break
                verify_certificate(proof)
                counts['exact_duals'] += 1
                clause = [-i-1 for i in selected]
                record = {'selected': selected, 'clause': clause, 'witness': {'kind': 'theta_dual'}, 'certificate': proof}
            assert clause and all(lit not in mdl for lit in clause)
            clauses.append(clause); solver.add_clause(clause); records.append(record)
        if exhausted:
            proof = solver.get_proof()
            (folder/'unsat.drat.gz').write_bytes(gzip.compress(('\n'.join(proof)+'\n').encode(), compresslevel=1, mtime=0))
        with gzip.open(folder/'formula.cnf.gz','wt',compresslevel=1) as stream:
            stream.write(f'p cnf {variables} {len(clauses)}\n')
            for clause in clauses: stream.write(' '.join(map(str,clause))+' 0\n')
        (folder/'cuts.json.gz').write_bytes(gzip.compress(json.dumps(records,separators=(',',':')).encode(),compresslevel=1,mtime=0))
        summary = {'scope':('all uniform d=19 completions' if dimension19 else 'all uniform completions in any dimension')+' of this fixed cubic A-B support',
                   'ab_edges':ab,'rectangles':len(rr),'variables':variables,'initial_clauses':initial,
                   'final_clauses':len(clauses),'counts':dict(counts),'seconds_budget':args.seconds,
                   'saturated_cover':True,'solver':'glucose42','dimension19':dimension19,
                   'elapsed_seconds':time.monotonic()-started,'solver_unsat':exhausted,
                   'independent_unsat_verified':False,'pending':pending,
                   'max_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        (folder/'summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary),flush=True)
    finally:
        worker.stop();solver.delete()


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--seconds',type=float,default=120)
    parser.add_argument('--all-dimensions', action='store_true', help='allow disconnected pairs; disable dimension-19 connectivity cuts')
    run(parser.parse_args())
