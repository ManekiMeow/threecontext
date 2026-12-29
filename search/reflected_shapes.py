"""One-sided cubic, no four-cycle. No graph catalogue is used.

Clarabel proposes dual weights. All constraints and the final check use
integer arithmetic. Run with NumPy, SciPy and Clarabel installed.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt

import clarabel
import numpy as np
from scipy import sparse


class System:
    def __init__(self):
        # Index 0 is the constant one. All other variables have |x| <= 100.
        self.size = 1
        self.eq, self.pos = defaultdict(Counter), defaultdict(Counter)
        self.soc = []

    def var(self):
        self.size += 1
        return self.size - 1

    def energy(self, n, k, row, e):
        # [[kn, row], [row, e]] >= 0 iff (kn+e, kn-e, 2 row) lies in L_3.
        self.soc.append([{n: k, e: 1}, {n: k, e: -1},
                         {j: 2*v for j, v in row.items()}])

    def certify(self):
        eq = [r for r in self.eq.values() if any(r.values())]
        pos = [r for r in self.pos.values() if any(r.values())]
        rows = eq + pos + [row for cone in self.soc for row in cone]
        entries = [(i, j-1, -v) for i, row in enumerate(rows)
                   for j, v in row.items() if j and v]
        i, j, x = zip(*entries)
        n = self.size - 1
        a = sparse.csc_matrix((x, (i, j)), shape=(len(rows), n), dtype=float)
        b = np.array([r.get(0, 0) for r in rows], dtype=float)
        cones = [clarabel.ZeroConeT(len(eq)), clarabel.NonnegativeConeT(len(pos))]
        cones.extend(clarabel.SecondOrderConeT(3) for _ in self.soc)
        cfg = clarabel.DefaultSettings()
        cfg.verbose = False
        cfg.max_threads = 1
        result = clarabel.DefaultSolver(sparse.csc_matrix((n, n)), np.zeros(n),
                                        a, b, cones, cfg).solve()

        # Exact separation. Round the dual into the dual cones, then
        # verify a strict upper bound allowing every variable its full range.
        y = iter(round(z*10**14) for z in result.z)
        weights = [next(y) for _ in eq] + [max(0, next(y)) for _ in pos]
        for _ in self.soc:
            t, u, v = next(y), next(y), next(y)
            weights.extend([max(t, isqrt(u*u + v*v)+1), u, v])
        lhs = [0]*self.size
        for row, w in zip(rows, weights, strict=True):
            for j, v in row.items():
                lhs[j] += v*w
        if not all(type(v) is int for v in lhs):
            raise TypeError("expecting integer arithmetic")
        bound = lhs[0] + 100*sum(map(abs, lhs[1:]))
        if bound >= 0:
            raise ValueError(f"No certificate: bound {bound}")
        return bound


def roots_a(p):
    """Groups on A have key (shares a neighbour with the root, degree)."""
    for d in p:
        for shared in product(*(range(n-(d == e)+1) for e, n in p.items())):
            if sum(shared) != 2*d:
                continue
            g = {(-1, d): 1}
            for (e, n), m in zip(p.items(), shared):
                g[1, e] = m
                g[0, e] = n-m-(d == e)
            g = {i: n for i, n in g.items() if n}
            cols = {}
            for indices in combinations_with_replacement(range(len(g)), 3):
                c = tuple(indices.count(i) for i in range(len(g)))
                if any(x > n or (x and c[0] and s == 0)
                       for x, ((s, _), n) in zip(c, g.items())):
                    continue
                t = tuple(sorted(list(g)[i][1] for i in indices))
                sig = tuple(sum(x for x, (s, r) in zip(c, g) if s == 1 and r == e)
                            for e in p)
                cols[c] = t, sig
            yield d, g, cols


def roots_b(p):
    """On B, group sharing vertices by the degree of the common neighbour."""
    for t in combinations_with_replacement(p, 3):
        if any(t.count(e) > n for e, n in p.items()):
            continue
        g = {(-1, 3): 1, (0, 3): 12-sum(t)}
        for e in p:
            g[e, 3] = t.count(e)*(e-1)
        g = {i: n for i, n in g.items() if n}
        cols = {}
        for d in p:
            if d in t:
                c = tuple(1 if s == -1 else d-1 if s == d else 0 for s, _ in g)
                cols[c] = d, tuple(t.count(e)-(e == d) for e in p)
            for indices in combinations_with_replacement(range(1, len(g)), d):
                c = tuple(indices.count(i) for i in range(len(g)))
                if any(x > n or (s > 0 and x > t.count(s))
                       for x, ((s, _), n) in zip(c, g.items())):
                    continue
                sig = tuple(sum(x for x, (s, _) in zip(c, g) if s == e) for e in p)
                cols[c] = d, sig
        yield t, g, cols


def problem(p):
    system = System()
    eq, pos = system.eq, system.pos
    for side, source in enumerate([roots_a, roots_b]):
        eq['n', side][0] = -9
        for root, groups, cols in source(p):
            n = system.var()
            eq['n', side][n] = 1
            if not side:
                a, b = {1: (9, 25), 2: (14, 15)}.get(root, (1, 1))
                pos['A', root][n] = -b
                pos['A', root][0] = a*p[root]
                pos['sum', 1, 3][n] = root
            else:
                for d in p:
                    pos['B', d][n] = -root.count(d)
                    pos['B', d][0] = d*p[d]
                    pos['sum', 0, d][n] = root.count(d)
            pos['single', 1-side, root][n] = 1
            eq['total', n][n] = -1
            eq['incident', n][n] = 1
            eq['cols', n][n] = -10
            flux = [{} for _ in groups]
            for i, ((s, d), m) in enumerate(groups.items()):
                eq['degree', n, i][n] = -d*m
                if s > 0:
                    eq['joint', n, i][n] = -m
                for j, r in enumerate(groups.values()):
                    if j >= i:
                        pos['pair', n, i, j][n] = m*(r-(i == j))

            for c, (label, sig) in cols.items():
                u, z, e = system.var(), system.var(), system.var()
                eq['cols', n][u] = 1
                if side:
                    eq['opp', n, label][u] = 1
                    eq['opp', n, label][n] = -p[label]
                eq['total', n][z] = 1
                eq['incident', n][z] = c[0]
                d, t = (label, root) if side else (root, label)
                eq['cross', d, t, c[0], sig][z] = 1-2*side
                pos['single', side, label][e] = -1
                system.energy(u, 1, {z: 1}, e)
                for i, (s, _) in enumerate(groups):
                    flux[i][z] = c[i]
                    eq['degree', n, i][u] = c[i]
                    if s > 0:
                        eq['joint', n, i][u] = c[0]*c[i]
                    for j in range(i, len(groups)):
                        pos['pair', n, i, j][u] = -c[i]*(c[j]-(i == j))

            for i, ((_, d), m) in enumerate(groups.items()):
                e = system.var()
                pos['sum', side, d][e] = -1
                system.energy(n, m, flux[i], e)
    return system


if __name__ == '__main__':
    for leaves in (0, 1):
        for i in range(1-leaves, 6-2*leaves):
            counts = (leaves, i, 10-2*i-3*leaves, i+2*leaves)
            p = {d: n for d, n in enumerate(counts, 1) if n}
            print(counts, problem(p).certify(), '< 0')
