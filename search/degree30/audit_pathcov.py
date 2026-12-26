"""Check the edge product bounds on the complex labelled control."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, ONE, E, I, R, averages, cells, problem
from pathcov import apply, label


def check():
    s = problem()
    b0, _e0, p0 = len(s.blocks), len(s.eq), len(s.pos)
    apply(s, enhanced=False)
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

        def degree(i, X, Y):
            return len(E[i].intersection(X)), len(E[i].intersection(Y))

        for y in A:
            d = degree(y, B, Z)
            data["d19", "half_second", d] += F(MASS[y] ** 2, 120 * 10000)
            for i in B:
                if i not in E[y]:
                    continue
                e = degree(i, A, Z)
                if d <= e:
                    data["four", "marked_energy", (d, e)] += F(
                        R[y][i] ** 2 + I[y][i] ** 2, 1200 * 10000
                    )
            for dest, K in enumerate([A, B]):
                for k in K:
                    for i in Z if dest else B:
                        if i not in E[y] or i not in E[k]:
                            continue
                        if y != k:
                            t = cells((A, B, Z), y, k)
                            counts = tuple(tuple(len(t[u, h]) for h in (1, 2, 3)) for u in range(3))
                            p = s.pairs[(0, dest), (), counts]
                            key = (
                                tuple(sorted(label(p.degree(l)) for l in [0, 1])),
                                p.counts[1 + dest][2],
                            )
                        else:
                            key = ("diagonal", label(d), label(degree(i, A, Z)))
                        a, b = R[y][i] + R[k][i], I[y][i] + I[k][i]
                        c = MASS[i]
                        terms = [
                            a * a + b * b,
                            a * c,
                            c * c,
                            (R[y][i] - R[k][i]) ** 2 + (I[y][i] - I[k][i]) ** 2,
                        ]
                        for j, x in enumerate(terms):
                            data["four", "pathcov", dest, key, j] += F(x, 60 * 100 * 10000)
    for key, i in s.ids.items():
        if key[0] in ("four", "d19"):
            vals[i] = data[key]

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    for i, row in enumerate(s.pos[p0:]):
        assert val(row) >= 0, ("pos", i, val(row))
    for block in s.blocks[b0:]:
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(x * den) for x in row] for row in g])
    print(
        "path covariances verified", len(s.blocks) - b0, "blocks", len(s.pos) - p0, "inequalities"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
