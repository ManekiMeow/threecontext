"""Reflected flux certificates for subcubic pairs with a leaf.

Run with Clarabel, NumPy and SciPy installed. The imported checker uses
the solver only to propose the dual weights. Final bounds are integers.
"""
from itertools import combinations_with_replacement, product
from reflected_shapes import System


def counts(D, leaves):
    sizes = {1: leaves, 2: D-2*leaves, 3: 10-D+leaves}
    return {d: n for d, n in sizes.items() if n}


def profiles(p, q):
    """Groups on the root side keyed by (common neighbours, degree)."""
    for d in p:
        possible = {sum(3-e for e in t)
                    for t in combinations_with_replacement(q, d)
                    if all(t.count(e) <= q[e] for e in q)}
        choices = []
        for e, n in p.items():
            limit = min(2, d, e, d-1 if d == e else 2)
            choices.append(combinations_with_replacement(range(limit+1), n-(e == d)))
        for groups in product(*choices):
            h = 2*d-sum(map(sum, groups))
            if h not in possible:
                continue
            g = {(-1, d): 1}
            for e, a in zip(p, groups):
                for i in sorted(set(a)):
                    g[i, e] = a.count(i)
            yield (d, h), g


def columns(g, q):
    for e in q:
        for indices in combinations_with_replacement(range(len(g)), e):
            c = tuple(indices.count(i) for i in range(len(g)))
            if any(j > m or (j and ((c[0] and s == 0) or (not c[0] and s == d)))
                   for j, ((s, d), m) in zip(c, g.items())):
                continue
            h = sum(j*(3-d) for j, (_, d) in zip(c, g))
            paths = sum(j*(s-c[0]) for j, (s, _) in zip(c, g) if s > 0)
            yield (e, h), c, paths


def problem(D, leaves):
    system = System()
    eq, pos = system.eq, system.pos
    # If both sides have a leaf, average the two orientations.
    same = leaves[0] == leaves[1]
    for side in range(1 if same else 2):
        rev = 0 if same else 1-side
        p, q = (counts(D, leaves[k]) for k in (side, rev))
        eq['total', side][0] = -9
        for label, g in profiles(p, q):
            d, h = label
            a = side, label
            n = system.var()
            eq['total', side][n] = 1
            pos['cap', side, d][n] = -75
            pos['cap', side, d][0] = {1: 27, 2: 70, 3: 75}[d]*p[d]
            pos['single', a][n] = 1
            eq['unit', n][n] = -1
            eq['inc', n][n] = 1
            eq['small', n][n] = -h
            for e, m in q.items():
                eq['colcount', n, e][n] = -m
                pos['neigh', side, e][0] = e*m
            for i, ((s, f), m) in enumerate(g.items()):
                eq['degree', n, i][n] = -m*f
                if s > 0:
                    eq['share', n, i][n] = -m*s
            flux = [{} for _ in g]
            for other, c, paths in columns(g, q):
                e, _ = other
                b = rev, other
                u, z, energy = system.var(), system.var(), system.var()
                eq['colcount', n, e][u] = 1
                eq['small', n][u] = (3-e)*c[0]
                eq['unit', n][z] = 1
                eq['inc', n][z] = c[0]
                if a != b:
                    key = 'cross', min(a, b), max(a, b), c[0], paths
                    eq[key][z] = 1 if a < b else -1
                pos['neigh', side, e][u] = -c[0]
                pos['sum', rev, e][u] = c[0]
                pos['single', b][energy] = -1
                system.energy(u, 1, {z: 1}, energy)
                for i, (s, _) in enumerate(g):
                    flux[i][z] = c[i]
                    eq['degree', n, i][u] = c[i]
                    if s > 0:
                        eq['share', n, i][u] = c[i]*c[0]
            for i, ((_, f), m) in enumerate(g.items()):
                energy = system.var()
                pos['sum', side, f][energy] = -1
                system.energy(n, m, flux[i], energy)
    return system


if __name__ == '__main__':
    for D in range(2, 8):
        for leaves in [(1, 1), (0, 1)]:
            print(D, leaves, problem(D, leaves).certify(), '< 0', flush=True)
