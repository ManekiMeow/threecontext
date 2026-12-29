"""Recompute the grouped wedge bounds on the complex labelled control.
Rescale off-diagonal entries so that each vertex's total outgoing energy is <=1.
Only the new wedge constraints are tested, not state, support or spectral cuts.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, E, I, R, cells, problem
from coupled import apply as coupled
from coupled import pair_names
from wedges import apply, name


def check(mode="five"):
    s = problem()
    coupled(s, dim=False, local=False)
    initial = (len(s.blocks), len(s.eq), len(s.pos))
    count = len(s.ids)
    apply(s, mode)
    values = Counter()

    def assign(row, x, key):
        if not row:
            assert not x
            return
        ((i, c),) = row.items()
        values[i, key] += F(x, c)

    def sq(i, j):
        return F(R[i][j] ** 2 + I[i][j] ** 2, 100 * MASS[i] * MASS[j])

    def norm(i, j, X):
        a, b = 0, 0
        for y in X:
            a += F(R[i][y] * R[y][j] - I[i][y] * I[y][j], 100 * MASS[y])
            b += F(R[i][y] * I[y][j] + I[i][y] * R[y][j], 100 * MASS[y])
        return (a * a + b * b) / (MASS[i] * MASS[j])

    data = Counter()

    def t(i):
        return F(MASS[i], 100)

    for A, B, Z in permutations(C):

        def deg(i, X, Y):
            return len(E[i].intersection(X)), len(E[i].intersection(Y))

        for i in A:
            d = deg(i, B, Z)
            q, h = Counter(), Counter()
            for X, Y, H in [(B, Z, q), (Z, B, h)]:
                for j in X:
                    if j in E[i]:
                        H[name(deg(j, A, Y), mode)] += sq(i, j)
            u, v = sum(q.values()), sum(h.values())
            assert u + v <= 1
            data["d19", "half_second", d] += t(i) ** 2 / 120
            data["four", "diag", d] += u * u / 60
            data["four", "diag_mix", d] += u * v / 60
            for a, x in q.items():
                for b, y in q.items():
                    data["four", "intra", d, a, b] += x * y / 60
                for b, y in h.items():
                    data["four", "inter", d, a, b] += x * y / 60
            for dest, X in enumerate([A, B]):
                for j in X:
                    if i == j:
                        continue
                    edge = ((0, 1),) if j in E[i] else ()
                    T = cells((A, B, Z), i, j)
                    counts = tuple(tuple(len(T[k, r]) for r in (1, 2, 3)) for k in range(3))
                    p = s.pairs[(0, dest), edge, counts]
                    key = (dest, edge, counts)
                    n = 540 + 60 * dest
                    assign(p.r, F(1, n), key)
                    assign(p.g[1][1], t(i) / n, key)
                    assign(p.g[2][2], t(j) / n, key)
                    if edge:
                        e = p.degree(1)
                        assign(s.energy[p.counts], t(i) * sq(i, j) / n, key)
                        data["d19", "square", (d, e)] += sq(i, j) / 600
                        data["d19", "half_product", (d, e)] += t(i) * t(j) / 1200
                        data["four", "edge4", (d, e)] += sq(i, j) ** 2 / 600
                        data["four", "edge2", d, e] += t(i) ** 2 / 1200
                    elif d <= p.degree(1):
                        label, flip = pair_names(p, dest)
                        if not flip:
                            data["four", "norm", (dest, label), 0] += (
                                norm(i, j, Z if dest else B) / n
                            )
                            if not dest:
                                data["four", "norm", (dest, label), 1] += norm(i, j, Z) / n
    vals = Counter({0: F(1)})
    for (i, key), x in values.items():
        assert i not in vals or vals[i] == x
        vals[i] = x
    for key, i in s.ids.items():
        if key[0] in ("four", "d19"):
            vals[i] = data[key]
            if i > count:
                assert abs(vals[i]) <= 1

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    b, e, p = initial
    for i, row in enumerate(s.eq[e:]):
        assert not val(row), ("eq", i, val(row))
    for i, row in enumerate(s.pos[p:]):
        assert val(row) >= 0, ("pos", i, val(row))
    for block in s.blocks[b:]:
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(x * den) for x in row] for row in g])
    print(
        mode,
        "complex wedge control verified",
        len(s.blocks) - b,
        "blocks",
        len(s.eq) - e,
        "equations",
        len(s.pos) - p,
        "inequalities",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
