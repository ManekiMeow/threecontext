"""Reflected-flow exclusion of 27 edges between a ten and an eleven.

Clarabel proposes dual weights. All constraints and the final check use
integer arithmetic. Only optional generation needs NumPy, SciPy and Clarabel.
"""

import gzip
import json
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path

FILE = Path(__file__).with_suffix(".json.gz")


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
        self.soc.append([{n: k, e: 1}, {n: k, e: -1}, {j: 2 * v for j, v in row.items()}])

    def certify(self, cert=None):
        eq = [r for r in self.eq.values() if any(r.values())]
        pos = [r for r in self.pos.values() if any(r.values())]
        rows = eq + pos + [row for cone in self.soc for row in cone]
        if cert is not None:
            weights = cert
            if len(weights) != len(rows) or not all(type(a) is int for a in weights):
                raise ValueError("weights")
            if min(weights[len(eq) : len(eq) + len(pos)]) < 0:
                raise ValueError("negative scalar weight")
            for j in range(len(eq) + len(pos), len(rows), 3):
                t, u, v = weights[j : j + 3]
                if t < 0 or t * t < u * u + v * v:
                    raise ValueError("outside dual cone")
            lhs = [0] * self.size
            for row, w in zip(rows, weights, strict=True):
                for j, v in row.items():
                    lhs[j] += v * w
            if not all(type(v) is int for v in lhs):
                raise TypeError("expecting integer arithmetic")
            bound = lhs[0] + 100 * sum(map(abs, lhs[1:]))
            if bound >= 0:
                raise ValueError(f"No certificate: bound {bound}")
            return bound

        import clarabel
        import numpy as np
        from scipy import sparse

        entries = [(i, j - 1, -v) for i, row in enumerate(rows) for j, v in row.items() if j and v]
        i, j, x = zip(*entries)
        n = self.size - 1
        a = sparse.csc_matrix((x, (i, j)), shape=(len(rows), n), dtype=float)
        b = np.array([r.get(0, 0) for r in rows], dtype=float)
        cones = [clarabel.ZeroConeT(len(eq)), clarabel.NonnegativeConeT(len(pos))]
        cones.extend(clarabel.SecondOrderConeT(3) for _ in self.soc)
        cfg = clarabel.DefaultSettings()
        cfg.verbose = False
        cfg.max_threads = 1
        result = clarabel.DefaultSolver(
            sparse.csc_matrix((n, n)), np.zeros(n), a, b, cones, cfg
        ).solve()

        for scale in [10**7, 10**9, 10**11, 10**14]:
            y = iter(round(z * scale) for z in result.z)
            weights = [next(y) for _ in eq] + [max(0, next(y)) for _ in pos]
            for _ in self.soc:
                t, u, v = next(y), next(y), next(y)
                weights.extend([max(t, isqrt(u * u + v * v) + 1), u, v])
            try:
                self.certify(weights)
                return weights
            except ValueError:
                pass
        raise ValueError("no dual found")


def columns(g, q):
    """Return the opposite label, counts by root-side group and path count."""
    for e in q:
        for indices in combinations_with_replacement(range(len(g)), e):
            c = tuple(indices.count(i) for i in range(len(g)))
            if any(
                j > m or (j and ((c[0] and s == 0) or (not c[0] and s == d)))
                for j, ((s, d), m) in zip(c, g.items())
            ):
                continue
            h = sum(j * (3 - d) for j, (_, d) in zip(c, g))
            paths = sum(j * (s - c[0]) for j, (s, _) in zip(c, g) if s > 0)
            yield (e, h), c, paths


def problem(order, fine):
    """Average by root degree, splitting by neighbor degree sum in fine mode."""
    system = System()
    eq, pos = system.eq, system.pos
    for side in range(2):
        rev = 1 - side
        p, q = order[side], order[rev]
        eq["total", side][0] = -9
        for d in p:
            possible = {}
            for t in combinations_with_replacement(q, d):
                if all(t.count(e) <= q[e] for e in q):
                    h = sum(3 - e for e in t)
                    possible.setdefault(h if fine else None, []).append(t)
            for h, lists in possible.items():
                a = side, (d, h)
                if not fine:
                    h = min(sum(3 - e for e in t) for t in lists)
                n = system.var()
                eq["total", side][n] = 1
                pos["cap", side, d][n] = -23425
                pos["cap", side, d][0] = {1: 8433, 2: 19881}.get(d, 23425) * p[d]
                pos["single", a][n] = 1
                eq["unit", n][n] = -1
                eq["inc", n][n] = 1
                if fine:
                    eq["small", n][n] = -h
                if fine:
                    eq["paths", n][n] = h - 2 * d
                for e, m in q.items():
                    eq["colcount", n, e][n] = -m
                    pos["neigh", side, e][0] = e * m
                # Group zero is the root. Other groups have key (intersection, degree).
                g = {(-1, d): 1}
                for f, m in p.items():
                    if m == (f == d):
                        continue
                    eq["count", n, f][n] = -m + int(f == d)
                    for s in range(min(2 * d - h, min(f, d) - int(d == f)) + 1):
                        g[(s, f)] = m - int(d == f)
                flux = [{} for _ in g]
                group_mass = []
                for i, ((s, f), m) in enumerate(g.items()):
                    y = n if i == 0 else system.var()
                    group_mass.append(y)
                    if i:
                        eq["count", n, f][y] = 1
                        if fine:
                            eq["paths", n][y] = s
                    eq["degree", n, i][y] = -f
                    if s > 0:
                        eq["share", n, i][y] = -s
                for other, c, paths in columns(g, q):
                    e, _ = other
                    if not any(t.count(e) >= c[0] and q[e] - t.count(e) >= 1 - c[0] for t in lists):
                        continue
                    if any(sum(j for j, (_, d0) in zip(c, g) if d0 == f) > m for f, m in p.items()):
                        continue
                    if sum(max(0, s) * j for (s, _), j in zip(g, c)) > 2 * d - h:
                        continue
                    b = rev, other if fine else (e, None)
                    u, z, energy = system.var(), system.var(), system.var()
                    eq["colcount", n, e][u] = 1
                    if fine:
                        eq["small", n][u] = (3 - e) * c[0]
                    eq["unit", n][z] = 1
                    eq["inc", n][z] = c[0]
                    key = "cross", min(a, b), max(a, b), c[0], paths
                    eq[key][z] = 1 if a < b else -1
                    pos["neigh", side, e][u] = -c[0]
                    pos["sum", rev, e][u] = c[0]
                    pos["single", b][energy] = -1
                    system.energy(u, 1, {z: 1}, energy)
                    for i, (s, _) in enumerate(g):
                        if c[i]:
                            flux[i][z] = c[i]
                            eq["degree", n, i][u] = c[i]
                            if s > 0:
                                eq["share", n, i][u] = c[i] * c[0]
                for i, (_, f) in enumerate(g):
                    energy = system.var()
                    pos["sum", side, f][energy] = -1
                    system.energy(group_mass[i], 1, flux[i], energy)
    return system


def seq(n, e):
    """Degree multiplicities allowed by low-row counts and the deficit budget."""
    for leaves in range(1 + (n - 9) * 25 // 16):
        for doubles in range((4 if n == 10 else 6) - leaves + 1):
            if 16 * 53 * leaves + 8 * 25 * doubles > 25 * 53 * (n - 9):
                continue
            still = e - 3 * n + 2 * leaves + doubles
            if still < 0:
                continue
            k = n - leaves - doubles
            for extra in combinations_with_replacement(range(still + 1), k):
                if sum(extra) != still:
                    continue
                L = [1] * leaves + [2] * doubles + [3 + i for i in extra]
                yield {j: L.count(j) for j in sorted(set(L))}


def run(create=False):
    data = [] if create else json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    for i, order in enumerate(product(seq(10, 27), seq(11, 27))):
        if create:
            for fine in (False, True):
                try:
                    weights = problem(order, fine).certify()
                    break
                except ValueError:
                    if fine:
                        raise
            data.append([fine, weights])
            print(i, order, fine, len(weights), flush=True)
        fine, weights = data[i]
        if type(fine) is not bool:
            raise ValueError("expected profile mode")
        problem(order, fine).certify(weights)
        counts[fine] += 1
    if sum(counts.values()) != len(data) or len(data) != 32:
        raise ValueError("coverage")
    print("checked degree sequences", dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
