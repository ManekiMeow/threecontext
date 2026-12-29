"""Rational check of the swapped projections on the labelled complex control."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, ONE, E, I, R, averages, cells, problem
from swapped import apply, label


def check(mode="medium"):
    s = problem()
    b0, e0, p0 = len(s.blocks), len(s.eq), len(s.pos)
    apply(s, mode)
    gram, _, freq, energy, _, _ = averages(s)
    vals = {0: F(1)}
    for key, p in s.pairs.items():
        vals[next(iter(p.r))] = F(freq[key], ONE)
        for i, a in enumerate(p.g):
            for j, x in enumerate(a):
                if x:
                    ((k, coeff),) = x.items()
                    vals[k] = F(gram[key, i, j], ONE * coeff)
        if p.edges:
            vals[next(iter(s.energy[p.counts]))] = F(energy[p.counts], ONE)
    data = Counter()
    for A, B, Z in permutations(C):
        for dest, Y in enumerate([A, B]):
            for j in A:
                for k in Y:
                    if j == k or k in E[j]:
                        continue
                    T = cells((A, B, Z), j, k)
                    counts = tuple(tuple(len(T[u, h]) for h in (1, 2, 3)) for u in range(3))
                    p = s.pairs[(0, dest), (), counts]
                    key = label(p, dest, mode)

                    def vector(X, k=k, j=j):
                        return (
                            sum(R[k][i] for i in X if i in E[j]),
                            sum(I[k][i] for i in X if i in E[j]),
                        )

                    a = vector(Z if dest else B)

                    def dot(u, v, k=k):
                        return F(sum(x * y for x, y in zip(u, v)), 100 * MASS[k])

                    den = 6000 if dest else 5400
                    data["four", "swap", dest, key, "norm"] += dot(a, a) / den
                    if not dest:
                        data["four", "swap", dest, key, "mix"] += dot(a, vector(Z)) / den
    for key, i in s.ids.items():
        if key[:2] == ("four", "swap"):
            vals[i] = data[key]

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    for i, row in enumerate(s.eq[e0:]):
        assert not val(row), ("eq", i, val(row))
    for i, row in enumerate(s.pos[p0:]):
        assert val(row) >= 0, ("pos", i, val(row))
    for block in s.blocks[b0:]:
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(x * den) for x in row] for row in g])
    print(
        "complex swapped projection control verified",
        len(s.blocks) - b0,
        "blocks",
        len(s.eq) - e0,
        "equations",
        len(s.pos) - p0,
        "inequalities",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
