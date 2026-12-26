"""Exact check of the conditional integer counts on the labelled control."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank
from audit_minimum import CONTEXTS as C
from audit_minimum import MASS, ONE, E, averages, problem
from countmat import apply, cls


def check():
    s = problem()
    p0, e0, b0 = len(s.pos), len(s.eq), len(s.blocks)
    apply(s)
    gram, _, freq, _, _, _ = averages(s)
    vals = {0: F(1)}
    for key, p in s.pairs.items():
        vals[next(iter(p.r))] = F(freq[key], ONE)
        for i, a in enumerate(p.g):
            for j, x in enumerate(a):
                if x:
                    ((k, coeff),) = x.items()
                    vals[k] = F(gram[key, i, j], ONE * coeff)
    data = Counter()
    for X, Y, Z in permutations(C):

        def degree(i, A, B):
            return len(E[i].intersection(A)), len(E[i].intersection(B))

        for i in X:
            d = degree(i, Y, Z)

            def counts(A, B, i=i, X=X):
                return Counter(cls(degree(y, B, X)) for y in A if i in E[y])

            a, b = counts(Y, Z), counts(Z, Y)
            t = F(MASS[i], 100)
            data["d19", "half_second", d] += t * t / 120
            for flag, w in enumerate((t, 10 - 9 * t)):
                for h in a:
                    for cross, H in enumerate((a, b)):
                        for k in H:
                            key = ("four", "countmat", bool(flag), bool(cross), (d, h, k))
                            data[key] += w * a[h] * H[k] / (64 * 60)
    for k, i in s.ids.items():
        if k[0] in ("four", "d19"):
            vals[i] = data[k]
            assert abs(vals[i]) <= 1

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    for i, row in enumerate(s.pos[p0:]):
        assert val(row) >= 0, ("pos", i, val(row))
    for i, row in enumerate(s.eq[e0:]):
        assert not val(row), ("eq", i, val(row))
    for i, block in enumerate(s.blocks[b0:]):
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(x * den) for x in row] for row in g])
    print(
        "conditional counts verified",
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
