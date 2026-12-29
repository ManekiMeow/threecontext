"""Indefinite sample with off diagonal entries scaled so each contraction holds."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, E, I, R, cells, problem
from coupled import apply as coupled
from coupled import pair_names
from fastcancel import apply
from wedges import apply as wedgename
from wedges import name


def check(mode="five"):
    s = problem()
    coupled(s, dim=False, local=False)
    wedgename(s, mode)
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
        return F(R[i][j] ** 2 + I[i][j] ** 2, 10000 * MASS[i] * MASS[j])

    def norm(i, j, X):
        a, b = 0, 0
        for y in X:
            a += F(R[i][y] * R[y][j] - I[i][y] * I[y][j], 10000 * MASS[y])
            b += F(R[i][y] * I[y][j] + I[i][y] * R[y][j], 10000 * MASS[y])
        return (a * a + b * b) / (MASS[i] * MASS[j])

    data = Counter()

    def t(i):
        return F(MASS[i], 100)

    for A, B, Z in permutations(C):

        def deg(i, X, Y):
            return len(E[i].intersection(X)), len(E[i].intersection(Y))

        assert sum(sq(i, j) for i in A for j in B) < 1
        for i in A:
            d = deg(i, B, Z)
            q = Counter()
            for j in B:
                if j in E[i]:
                    e = deg(j, A, Z)
                    q[name(e, mode)] += sq(i, j)
                    data["d19", "square", (d, e)] += sq(i, j) / 600
                    data["d19", "half_product", (d, e)] += t(i) * t(j) / 1200
                    data["four", "edge4", (d, e)] += sq(i, j) ** 2 / 600
            for a, x in q.items():
                for b, y in q.items():
                    data["four", "intra", d, a, b] += x * y / 60
            for j in A:
                if i == j:
                    continue
                T = cells((A, B, Z), i, j)
                counts = tuple(tuple(len(T[k, r]) for r in (1, 2, 3)) for k in range(3))
                p = s.pairs[(0, 0), (), counts]
                S = T[1, 3]
                if not S:
                    continue
                ix = p.cell(1, 3)
                iy = p.projections[0, 1, 3]
                h = F(sum(R[i][b] for b in S), 10000)
                iz = p.projections[1, 1, 3]
                cross = sum(F(R[i][b] * R[j][b] + I[i][b] * I[j][b], 1000000 * MASS[b]) for b in S)
                M = sum(t(b) for b in S)
                X = sum(sq(i, b) for b in S)
                key = counts
                for a, y in zip(
                    (p.r, p.g[1][1], p.g[ix][ix], p.g[iy][ix], p.g[iy][iy], p.g[iy][iz]),
                    (F(1), t(i), M, h, t(i) * X, cross),
                ):
                    assign(a, y / 540, key)
                e = p.degree(1)
                if d <= e:
                    label, flip = pair_names(p, 0)
                    if not flip:
                        data["four", "norm", (0, label), 0] += norm(i, j, B) / 540
                        data["four", "norm", (0, label), 1] += norm(i, j, Z) / 540
    vals = Counter({0: F(1)})
    for (i, key), x in values.items():
        assert i not in vals or vals[i] == x
        vals[i] = x
    for key, i in s.ids.items():
        if key[0] in ("four", "d19"):
            vals[i] = data[key]
            if i >= count:
                assert abs(vals[i]) <= 1, key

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
        "complex cancellation control verified",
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
