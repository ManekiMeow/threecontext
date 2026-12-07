"""Proof-producing pilot for unrestricted uniform-probability d=19 supports.

The degree-profile catalog is exhaustive. Individual SAT runs may be bounded;
only independently checked UNSAT traces can close a profile. Every learned cut
has an exact combinatorial witness or an integer theta-dual certificate.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import itertools
import json
import os
from pathlib import Path
import resource
import time
if not __debug__:
    raise RuntimeError('Do not run exact checks with python -O')
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'

TYPES = ((2, 4), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4))
PARTS = tuple(tuple(range(10*k, 10*k+10)) for k in range(3))
PAIRS = tuple((u, v) for u in range(30) for v in range(u+1, 30) if u//10 != v//10)


def profile_catalog():
    profiles = []
    for a, d, f in itertools.product(range(4), range(4), range(2)):
        if a*d or f*(a+d):
            continue
        for b in range(11-a-d-f):
            for c in range(11-a-d-f-b):
                profiles.append((a, b, c, d, 10-a-d-f-b-c, f))
    profiles.sort()
    totals = [tuple(sum(n*t[k] for n, t in zip(p, TYPES)) for k in range(2)) for p in profiles]
    index = defaultdict(list)
    for p, total in zip(profiles, totals):
        index[total].append(p)
    reverse = [TYPES.index(t[::-1]) for t in TYPES]
    def image(triple, order):
        result = []
        for k, old in enumerate(order):
            old_others = [j for j in range(3) if j != old]
            new_others = [order[j] for j in range(3) if j != k]
            p = triple[old]
            result.append(p if new_others == old_others else tuple(p[j] for j in reverse))
        return tuple(result)
    classes, labelled = {}, 0
    for a, ta in zip(profiles, totals):
        for b, tb in zip(profiles, totals):
            if ta[0] != tb[0]:
                continue
            for c in index[ta[1], tb[1]]:
                triple = (a, b, c)
                orbit = {image(triple, o) for o in itertools.permutations(range(3))}
                key = min(orbit)
                classes[key] = len(orbit)
                labelled += 1
    assert sum(classes.values()) == labelled
    return {'types': TYPES, 'context_profiles': len(profiles), 'labelled_triples': labelled,
            'classes': len(classes), 'profiles': sorted(classes),
            'orbit_sizes': [classes[p] for p in sorted(classes)],
            'scope': 'complete necessary degree profiles, not a support census or realizability proof'}


def degrees(profile):
    result = []
    for k, counts in enumerate(profile):
        others = [j for j in range(3) if j != k]
        for n, kind in zip(counts, TYPES):
            result.extend([{others[0]: kind[0], others[1]: kind[1]} for _ in range(n)])
    assert len(result) == 30
    return result


def build(profile, lex=True, saturated_cover=True, scalar_cover=False):
    from pysat.card import CardEnc, EncType
    from pysat.formula import IDPool
    pool, clauses = IDPool(), []
    edge = {p: pool.id(('edge', *p)) for p in PAIRS}
    def e(u, v): return edge[tuple(sorted((u, v)))]
    def gate_and(a, b, name):
        z = pool.id(name)
        clauses.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z
    def equal(lits, bound):
        clauses.extend(CardEnc.equals(lits, bound=bound, vpool=pool, encoding=EncType.seqcounter).clauses)
    ds = degrees(profile)
    for a, b, c in itertools.product(*PARTS):
        clauses.append([-e(a, b), -e(a, c), -e(b, c)])
    for u in range(30):
        for k, d in ds[u].items():
            equal([e(u, v) for v in PARTS[k]], d)
    # Common-neighbour gates, separately retained by intermediate context.
    common, paths = {}, {}
    for u, v in itertools.combinations(range(30), 2):
        z = []
        for w in range(30):
            if w//10 not in (u//10, v//10):
                lit = gate_and(e(u, w), e(v, w), ('two_path', u, v, w))
                paths[u, v, w] = lit
                z.append(lit)
        h = pool.id(('common', u, v)); common[u, v] = h
        clauses.append([-h]+z)
        clauses.extend([[-x, h] for x in z])
    def h(u, v): return common[tuple(sorted((u, v)))]
    for u in range(30):
        for k, part in enumerate(PARTS):
            eligible = [v for v in part if v != u]
            for v, w in itertools.combinations(eligible, 2):
                clause = [h(u, v), h(u, w)]
                if k != u//10: clause += [e(u, v), e(u, w)]
                clauses.append(clause)  # Corollary 60: at most one uncovered event.
    if scalar_cover:
        # Lemma 81 applies only under the E^2-scalar hypothesis. Keeping this
        # optional preserves the general uniform formulas and their hashes.
        for u in range(30):
            for v in PARTS[u//10]:
                if u != v: clauses.append([h(u,v)])
            other = [v for v in range(30) if v//10 != u//10]
            if sum(ds[u].values()) == 7:
                for v in other: clauses.append([e(u,v),h(u,v)])
            else:
                assert sum(ds[u].values()) == 6
                for v,w in itertools.combinations(other,2):
                    clauses.append([e(u,v),h(u,v),e(u,w),h(u,w)])
    # Proposition 39: every same-context pair has a length-three path.
    for part in PARTS:
        for u, v in itertools.combinations(part, 2):
            z = [gate_and(h(u, w), e(v, w), ('three_path', u, v, w))
                 for w in range(30) if w//10 != u//10]
            clauses.append(z)
    saturated = {u for u in range(30) if tuple(ds[u].values()) in ((2, 4), (4, 2), (4, 4))}
    if saturated_cover:
        for u in saturated:
            for v in range(30):
                if u//10 != v//10: clauses.append([e(u,v), h(u,v)])
    for u, v in PAIRS:
        if u in saturated and v in saturated and ds[u][v//10] != ds[v][u//10]:
            clauses.append([-e(u, v)])
    for part in PARTS:
        for u, v in itertools.combinations(part, 2):
            if u not in saturated or v not in saturated:
                continue
            assert ds[u] == ds[v] and 2 in ds[u].values()
            for k, d in ds[u].items():
                equal([paths[u, v, w] for w in PARTS[k]], 0 if d == 2 else 2)
    if lex:
        # A lexicographically maximal upper-triangular adjacency string under
        # type-preserving permutations satisfies all these row orders.
        for part in PARTS:
            for u, v in zip(part, part[1:]):
                if ds[u] != ds[v]: continue
                prefix = pool.id(('prefix', u, v, -1)); clauses.append([prefix])
                for w in range(30):
                    if w//10 == u//10: continue
                    a, b = e(u, w), e(v, w)
                    clauses.append([-prefix, a, -b])
                    nxt = pool.id(('prefix', u, v, w))
                    clauses.extend([[-nxt, prefix], [-nxt, -a, b], [-nxt, a, -b],
                                    [-prefix, a, b, nxt], [-prefix, -a, -b, nxt]])
                    prefix = nxt
    return clauses, edge, pool.top


def check_structure(profile, edges, lex=True, saturated_cover=False, scalar_cover=False):
    """Direct graph checks independent of auxiliary SAT variables."""
    ds = degrees(profile)
    adj = [set() for _ in range(30)]
    for u, v in edges: adj[u].add(v); adj[v].add(u)
    assert all(not adj[u] & adj[v] for u, v in edges)
    for u in range(30):
        assert all(len(adj[u] & set(PARTS[k])) == d for k, d in ds[u].items())
        for k, part in enumerate(PARTS):
            missed = [v for v in part if v != u and not adj[u] & adj[v]
                      and (k == u//10 or v not in adj[u])]
            assert len(missed) <= 1
        if scalar_cover:
            missed = [v for v in range(30) if v != u and v not in adj[u] and not adj[u]&adj[v]]
            assert len(missed) <= 1 and all(v//10 != u//10 for v in missed)
            assert not missed or sum(ds[u].values()) == 6
    sat = {u for u in range(30) if tuple(ds[u].values()) in ((2, 4), (4, 2), (4, 4))}
    if saturated_cover:
        for u in sat:
            assert all(v in adj[u] or adj[u] & adj[v] for v in range(30) if v//10 != u//10)
    for u, v in edges:
        assert u not in sat or v not in sat or ds[u][v//10] == ds[v][u//10]
    for part in PARTS:
        for u, v in itertools.combinations(part, 2):
            assert any(adj[a] & adj[v] for a in adj[u])
            if u in sat and v in sat:
                assert ds[u] == ds[v] and 2 in ds[u].values()
                for k, d in ds[u].items():
                    assert len(adj[u] & adj[v] & set(PARTS[k])) == (0 if d == 2 else 2)
        if lex:
            for u, v in zip(part, part[1:]):
                if ds[u] == ds[v]:
                    assert tuple(int(w in adj[u]) for w in range(30) if w//10 != u//10) >= tuple(int(w in adj[v]) for w in range(30) if w//10 != v//10)
    return adj


def structural_cut(edges, dimension19=True):
    import networkx as nx
    from overnight30_screen import components, hall_deficiency
    adj = [set() for _ in range(30)]
    for u, v in edges: adj[u].add(v); adj[v].add(u)
    for k, l in itertools.combinations(range(3), 2):
        vertices = set(PARTS[k]+PARTS[l])
        cc = components(adj, vertices)
        if dimension19 and len(cc) > 1:
            subset = set(cc[0])
            cut = sorted({tuple(sorted((u, v))) for u in subset for v in vertices-subset if u//10 != v//10})
            return cut, {'kind': 'connectivity_d19', 'pair': [k, l], 'subset': sorted(subset)}
        subset = hall_deficiency(adj, PARTS[k], PARTS[l])
        if subset is not None:
            neighbors = set().union(*(adj[u] for u in subset)) & set(PARTS[l])
            cut = [(u, v) for u in subset for v in PARTS[l] if v not in neighbors]
            return cut, {'kind': 'hall', 'pair': [k, l], 'subset': subset, 'neighbors': sorted(neighbors)}
    graph = nx.Graph(); graph.add_nodes_from(range(30)); graph.add_edges_from(edges)
    for independent in nx.find_cliques(nx.complement(graph)):
        if len(independent) >= 11:
            subset = sorted(independent[:11])
            cut = [(u, v) for u, v in itertools.combinations(subset, 2) if u//10 != v//10]
            return cut, {'kind': 'uniform_independent11', 'subset': subset}
    return None


def run_case(args):
    from pysat.solvers import Cadical153
    from event30_c5_phases import NumericalWorker, factor_certificate
    from overnight30_fast_dual import verify_certificate
    catalog = profile_catalog(); profile = catalog['profiles'][args.case]
    folder = args.output; folder.mkdir(parents=True, exist_ok=True)
    if (folder/'summary.json').exists(): raise ValueError('Use a fresh output directory')
    started = time.monotonic()
    clauses, edge, variables = build(profile)
    initial_count = len(clauses)
    solver = Cadical153(bootstrap_with=clauses, with_proof=True)
    worker = NumericalWorker(); counts = Counter(); pending = []; exhausted = False
    records = []
    try:
        while time.monotonic()-started < args.seconds:
            solver.conf_budget(3000)
            answer = solver.solve_limited()
            if answer is None: counts['sat_budget_yields'] += 1; continue
            if not answer: exhausted = True; break
            counts['models'] += 1
            mdl = set(x for x in solver.get_model() if x > 0)
            edges = [p for p in PAIRS if edge[p] in mdl]
            check_structure(profile, edges, saturated_cover=True)
            cut = structural_cut(edges)
            if cut:
                missing, witness = cut
                clause = [edge[p] for p in missing]
                counts[witness['kind']] += 1
                record = {'edges': edges, 'clause': clause, 'witness': witness}
            else:
                remaining = args.seconds-(time.monotonic()-started)
                numeric = worker.call('full_dual', edges, min(10, remaining))
                proof = factor_certificate(edges, numeric)
                if proof is None:
                    pending.append({'edges': edges, 'error': numeric.get('error'),
                                    'upper_numeric': numeric.get('theta_dual_upper_numeric')})
                    break  # Never remove an unproved support.
                verify_certificate(proof)
                clause = [edge[p] for p in PAIRS if p not in set(edges)]
                counts['exact_duals'] += 1
                record = {'edges': edges, 'clause': clause, 'witness': {'kind': 'theta_dual'}, 'certificate': proof}
            assert clause and not any(x in mdl for x in clause)
            records.append(record); clauses.append(clause); solver.add_clause(clause)
        if exhausted:
            proof = solver.get_proof()
            (folder/'unsat.drat.gz').write_bytes(gzip.compress(('\n'.join(proof)+'\n').encode(), compresslevel=1, mtime=0))
        with gzip.open(folder/'formula.cnf.gz', 'wt', compresslevel=1) as stream:
            stream.write(f'p cnf {variables} {len(clauses)}\n')
            for clause in clauses: stream.write(' '.join(map(str, clause))+' 0\n')
        (folder/'cuts.json.gz').write_bytes(gzip.compress(json.dumps(records, separators=(',', ':')).encode(), compresslevel=1, mtime=0))
        summary = {'case': args.case, 'profile': profile, 'scope': 'uniform probabilities, dimension 19; arbitrary complex overlaps',
                   'seconds_budget': args.seconds, 'elapsed_seconds': time.monotonic()-started,
                   'variables': variables, 'initial_clauses': initial_count, 'final_clauses': len(clauses),
                   'saturated_cover': True,
                   'counts': dict(counts), 'solver_unsat': exhausted, 'independent_unsat_verified': False,
                   'pending': pending, 'max_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        (folder/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
        print(json.dumps(summary), flush=True)
    finally:
        worker.stop(); solver.delete()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('catalog'); p.add_argument('output', type=Path)
    p = sub.add_parser('run'); p.add_argument('--case', type=int, required=True)
    p.add_argument('--seconds', type=float, default=120); p.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'catalog':
        data = profile_catalog(); args.output.write_text(json.dumps(data, indent=2)+'\n')
        print(json.dumps({k: v for k, v in data.items() if k not in ('profiles', 'orbit_sizes')}))
    else: run_case(args)


if __name__ == '__main__':
    main()
