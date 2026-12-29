"""Rational audit of the second-projection refinement of swapped.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

import twice
from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, ONE, E, I, R, averages, problem
from swapped_twice import apply


def check(medium=False):
    s = problem()
    s.mode = "focus"
    twice.apply(s)
    b0, e0 = len(s.blocks), len(s.eq)
    n = len(s.ids)
    apply(s, medium)
    assert len(s.ids) == n
    gram, _, freq, energy, _, _ = averages(s)
    vals = Counter({0: F(1)})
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
    for A, X, Z in permutations(C):
        for j in A:
            d = (len(E[j].intersection(X)), len(E[j].intersection(Z)))
            for k in Z:
                a = b = c = e = 0
                for i in X:
                    if i not in E[j]:
                        continue
                    a += R[k][i]
                    b += I[k][i]
                    c += F(R[k][i] * R[i][j] - I[k][i] * I[i][j], MASS[i])
                    e += F(R[k][i] * I[i][j] + I[k][i] * R[i][j], MASS[i])
                data[d, 0] += F(a * c + b * e, 60 * 100 * MASS[k])
                data[d, 1] += F(c * c + e * e, 60 * 100 * MASS[k])
    for d, k in data:
        i = 1 if d <= d[::-1] else 2
        key = "twice", min(d, d[::-1]), (i + 2 * k, i + 2)
        vals[s.ids[key]] = data[d, k]

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    for i, row in enumerate(s.eq[e0:]):
        assert not val(row), ("eq", i, val(row))
    for block in s.blocks[b0:]:
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(x * den) for x in row] for row in g])
    print(
        "second-projection refinement verified",
        len(s.blocks) - b0,
        "blocks",
        len(s.eq) - e0,
        "equations",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
