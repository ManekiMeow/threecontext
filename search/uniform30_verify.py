"""Replay rectangle-enumeration cuts and independently check the UNSAT trace.

Requires python-sat for regenerating the CNF and a separately built drat-trim
binary. No floating-point calculation is used by this verifier.
"""
import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

from overnight30_fast_dual import verify_certificate, require
from uniform30_rectangles import build, graph_edges, validate


def verify(folder, drat, regenerate=False, audit_only=False, write_audit=True):
    summary = json.loads((folder/'summary.json').read_text())
    ab = [tuple(e) for e in summary['ab_edges']]
    saturated_cover = summary.get('saturated_cover', False)
    dimension19 = summary.get('dimension19', True)
    rr, clauses, variables = build(ab, saturated_cover=saturated_cover, require_connected=dimension19)
    require((len(rr), variables, len(clauses)) ==
            (summary['rectangles'], summary['variables'], summary['initial_clauses']), 'base CNF differs')
    records = json.loads(gzip.decompress((folder/'cuts.json.gz').read_bytes()))
    bounds = []
    for record in records:
        selected = record['selected']
        require(selected == sorted(set(selected)) and len(selected) == 10, 'invalid selection')
        require(all(type(i) is int and 0 <= i < len(rr) for i in selected), 'invalid rectangle index')
        edges = graph_edges(ab, rr, selected)
        validate(edges, saturated_cover=saturated_cover)
        adj = [set() for _ in range(30)]
        for u, v in edges: adj[u].add(v); adj[v].add(u)
        witness = record['witness']; kind = witness['kind']
        expected = [-i-1 for i in selected]
        if kind == 'theta_dual':
            cert = record['certificate']
            require(cert['n'] == 30 and cert['edges'] == [list(e) for e in edges], 'dual is for another graph')
            bounds.append(str(verify_certificate(cert)))
        elif kind == 'uniform_independent11':
            subset = set(witness['subset'])
            require(len(subset) == 11 and subset <= set(range(30)), 'invalid independent set')
            require(all(not adj[u] & subset for u in subset), 'set is not independent')
            expected = [-selected[v-20]-1 for v in witness['subset'] if v >= 20]
        elif kind == 'connectivity_d19':
            require(dimension19, 'dimension-specific cut in all-dimensions search')
            k, l = witness['pair']
            require(k in (0, 1) and l == 2, 'invalid pair')
            vertices = set(range(10*k, 10*k+10)) | set(range(20,30))
            subset = set(witness['subset'])
            require(bool(subset) and subset < vertices, 'invalid component')
            require(all(not adj[u] & (vertices-subset) for u in subset), 'component has crossing edges')
            side = {u for u in subset if u//10 == k}
            require(bool(side) and len(side) < 10, 'component has invalid side')
            expected = [i+1 for i,r in enumerate(rr) if set(r[k]) & side and set(r[k])-side]
        elif kind == 'hall':
            k, l = witness['pair']; subset = set(witness['subset'])
            require(0 <= k < l <= 2 and bool(subset) and all(u//10 == k for u in subset), 'invalid Hall set')
            neighbors = set().union(*(adj[u] for u in subset)) & set(range(10*l,10*l+10))
            require(len(neighbors) < len(subset), 'no Hall deficiency')
        else:
            raise ValueError('unknown cut type')
        require(record['clause'] == expected and bool(expected), 'incorrect learned clause')
        require(all((lit > 0) != (abs(lit)-1 in selected) for lit in expected), 'cut does not reject model')
        clauses.append(expected)
    expected_cnf = f'p cnf {variables} {len(clauses)}\n' + ''.join(
        ' '.join(map(str,c))+' 0\n' for c in clauses)
    cnf_file = folder/'formula.cnf.gz'
    require(cnf_file.exists() or regenerate or audit_only, 'CNF omitted; use --regenerate')
    cnf = gzip.decompress(cnf_file.read_bytes()) if cnf_file.exists() else expected_cnf.encode()
    require(cnf == expected_cnf.encode(), 'published CNF is not the reconstructed formula')
    require(len(clauses) == summary['final_clauses'], 'final clause count differs')
    report = {'cuts_verified': len(records), 'exact_theta_bounds': bounds,
              'dimension19_cuts': sum(r['witness']['kind'] == 'connectivity_d19' for r in records),
              'cnf_sha256': hashlib.sha256(cnf).hexdigest(),
              'independent_unsat_verified': False}
    if audit_only:
        recorded = json.loads((folder/'audit.json').read_text())
        require(recorded['cnf_sha256'] == report['cnf_sha256'], 'recorded audit covers a different formula')
        require(recorded['cuts_verified'] == len(records) and recorded['exact_theta_bounds'] == bounds,
                'recorded audit covers different cuts')
        report['recorded_independent_unsat_verified'] = recorded['independent_unsat_verified']
        return report  # Do not overwrite the actual independent checker audit.
    if summary['solver_unsat']:
        proof_file = folder/'unsat.drat.gz'
        if proof_file.exists():
            proof = gzip.decompress(proof_file.read_bytes())
        else:
            require(regenerate, 'proof omitted; use --regenerate')
            from pysat.solvers import Solver
            engine = summary.get('solver', 'cadical153')
            require(engine in ('cadical153', 'glucose42'), 'unknown solver')
            with Solver(name=engine, bootstrap_with=clauses, with_proof=True) as solver:
                require(solver.solve() is False, 'reconstructed formula is not UNSAT')
                proof = ('\n'.join(solver.get_proof())+'\n').encode()
        with tempfile.TemporaryDirectory(prefix='uniform30-verify-') as tmp:
            path = Path(tmp)
            (path/'formula.cnf').write_bytes(cnf); (path/'proof.drat').write_bytes(proof)
            proc = subprocess.run([str(drat), str(path/'formula.cnf'), str(path/'proof.drat')],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
        log = proc.stdout.decode(errors='replace')
        require(proc.returncode == 0 and 's VERIFIED' in log, 'independent DRAT check failed: '+log[-1000:])
        report.update(independent_unsat_verified=True,
                      proof_sha256=hashlib.sha256(proof).hexdigest())
        if write_audit: (folder/'drat-check.log').write_text(log)
    if write_audit: (folder/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not run exact checks with python -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--drat', type=Path, required=True)
    parser.add_argument('--regenerate', action='store_true', help='reconstruct omitted CNF and SAT proof')
    parser.add_argument('--audit-only', action='store_true', help='verify cuts and formula binding to a recorded audit; do not rerun DRAT')
    args = parser.parse_args()
    print(json.dumps(verify(args.folder, args.drat, args.regenerate, args.audit_only)))
