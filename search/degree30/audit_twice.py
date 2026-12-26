"""Recompute the second-projection blocks from labelled vectors, exactly.

Run with Python 3.10+ and assertions enabled. H33 and its refinement
must satisfy every new PSD block. The independent complex data are
indefinite and test only the entry identities and symmetry reductions.
"""

from collections import Counter, defaultdict
from itertools import permutations
from math import lcm

from audit_h33 import Data, Named, View, h33, refined_h33, psd_rank
from twice import apply


class Geometry:
    """Input R+iI is D times a Hermitian event Gram with diagonal masses.

    Coefficients of vectors are Gaussian integers in units of 1/L²,
    with L the lcm of all masses. This permits two projections exactly.
    """

    def __init__(self, R, I, E, C, one):
        self.R, self.I, self.E = R, I, E
        self.L = lcm(*(R[i][i] for X in C for i in X))
        D = sum(R[i][i] for i in C[0])
        self.weight, r = divmod(10 * one, D * self.L**2)
        assert not r

    def vector(self, indices):
        return [(i, self.L**2, 0) for i in indices]

    def project(self, u, X):
        out = []
        for j in X:
            a = b = 0
            for i, x, y in u:
                a += self.R[j][i] * x - self.I[j][i] * y
                b += self.R[j][i] * y + self.I[j][i] * x
            t = self.R[j][j]
            assert a % t == b % t == 0
            if a or b:
                out.append((j, a // t, b // t))
        return out

    def inner(self, u, v):
        return sum(
            x * (self.R[i][j] * a - self.I[i][j] * b) + y * (self.R[i][j] * b + self.I[i][j] * a)
            for i, x, y in u
            for j, a, b in v
        )

    def direct(self, orders, d, dest, names, focus):
        """Unconditional average over the root, without sampling a partner."""
        n = len(names) + (10 if dest == 0 else 8)
        out = [[0] * n for _ in range(n)]
        for A, B, C in orders:
            scale, r = divmod(self.weight, len(orders) * len(A))
            assert not r
            X, Y = (C, B) if dest == 2 else (B, C)
            for i in A:
                N = self.E[i]
                if (len(N.intersection(B)), len(N.intersection(C))) != d:
                    continue
                f = self.vector([i])
                sx, sy = [self.vector(N.intersection(T)) for T in (X, Y)]
                px, py = [self.project(f, T) for T in (X, Y)]
                V = [f, sx, sy, px, py, self.project(sx, Y), self.project(sy, X)]
                if dest == 0:
                    V.append(self.project(px, Y))
                V.append(self.project(py, X))
                groups = defaultdict(list)
                for j in A if dest == 0 else X:
                    if i == j:
                        continue
                    common = N & self.E[j]
                    if dest == 0:
                        key = tuple(len(common.intersection(T)) for T in (B, C))
                        if focus:
                            key = tuple(min(2, z) for z in key)
                    else:
                        key = j in N, len(common.intersection(Y))
                    groups[key].append(j)
                assert groups.keys() <= set(names)
                V.extend(self.vector(groups[k]) for k in names)
                if dest == 0:
                    V.append(f)
                assert len(V) == n
                for a, u in enumerate(V):
                    for b, v in enumerate(V):
                        out[a][b] += scale * self.inner(u, v)
        return out


def check(s, geometry, orders, vals, exchanged=None, focus=False):
    """Fill all auxiliary variables and compare each block entry to direct data."""
    named = exchanged is not None
    ids = s.bank.ids if named else s.ids
    s.mode = "focus" if focus else ""
    start = len(s.blocks)
    if named:
        apply(s, exchanged)
    else:
        apply(s)
    truth = {}
    for d in sorted({p.degree() for p in s.rows(0)}):
        if not named and d[0] > d[1]:
            continue
        for dest in range(3):
            if dest == 2 and not named and d[0] == d[1]:
                continue
            table = exchanged if named and dest == 2 else s
            names = {}
            for p in table.rows(int(dest != 0), d[::-1] if dest == 2 else d):
                if dest:
                    key = bool(p.edges), p.counts[2][2]
                else:
                    key = tuple(z[2] for z in p.counts[1:])
                    if focus:
                        key = tuple(min(2, z) for z in key)
                names[key] = None
            truth[d, dest] = geometry.direct(orders, d, dest, names, focus)

    stats = Counter()
    # Existing table entries are scaled by one. Double projections use
    # one * L² to accommodate the extra two denominators in their Gram.
    for label, idx in ids.items():
        if named:
            if label[0] != s.order:
                continue
            label = label[1:]
        if label[0] == "twice":
            _, d, (i, j) = label
            if i < 5:
                i, j = i + 4, j + 4
            vals[idx] = truth[d, 0][i][j]
            stats["aux"] += 1
    for (sig, target), block in zip(truth.items(), s.blocks[start:], strict=True):
        assert len(block) == len(target)
        for i, row in enumerate(block):
            assert len(row) == len(target)
            for j, x in enumerate(row):
                assert sum(vals[k] * c for k, c in x.items()) == target[i][j], (sig, i, j)
        if named:
            psd_rank(target)
        stats.update(blocks=1, entries=len(target) ** 2)
    return stats


def audit(sizes, G):
    t = Data(sizes, G)
    bank = Named(t)
    views = {order: View(bank, order) for order in permutations(range(3))}
    for v in views.values():
        v.observe()
    data = Geometry(G, [[0] * len(G) for _ in G], t.E, t.C, t.one)
    assert t.L == data.L
    vals = {j: t.L**2 * x for j, x in bank.values.items()}
    for focus in (False, True):
        total = Counter()
        for (a, b, c), v in views.items():
            total.update(check(v, data, [v.C], vals, views[a, c, b], focus))
        print(t.sizes, "PSD", "focus" if focus else "full", dict(total))


def complex_control():
    from audit_minimum import CONTEXTS, E, R, I, ONE, L, averages, problem

    s = problem()
    data = Geometry(R, I, E, CONTEXTS, ONE)
    assert data.L == L
    gram, _, _, _, _, _ = averages(s)
    vals = {}
    for key, p in s.pairs.items():
        for i, row in enumerate(p.g):
            for j, term in enumerate(row):
                if term:
                    ((idx, c),) = term.items()
                    v, rem = divmod(gram[key, i, j], c)
                    assert not rem and vals.setdefault(idx, L**2 * v) == L**2 * v
    for focus in (False, True):
        total = check(s, data, list(permutations(CONTEXTS)), vals, focus=focus)
        print("complex identities", "focus" if focus else "full", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit(*h33())
    audit(*refined_h33())
    complex_control()
