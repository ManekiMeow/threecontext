"""Exact controls for angle_measures over rational projection triples.

These test the principal-angle layer, not GHZ event realizability.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm, prod

from angle_measures import build
from audit_h33 import psd_rank
from model import System


def audit(extra, dim):
    # Eight reduced trines. On the final block use three orthogonal lines
    # or two orthogonal lines and a third of coordinates (3/5,4/5).
    s = System()
    weighted = []
    ans = Counter()
    ds = set()
    Q = 6
    for A, B, C in permutations(range(3)):
        for trine, mult in ((True, 8), (False, 1)):

            def overlap(i, j, trine=trine):
                if i == j:
                    return F(1)
                if trine:
                    return F(-1, 2)
                if extra or 2 not in (i, j):
                    return F(0)
                return F(3 + min(i, j), 5)

            M = {
                (x, y): overlap(i, j)
                for x, i in zip("abc", (A, B, C))
                for y, j in zip("abc", (A, B, C))
            }
            r, u, v = M["b", "c"], M["a", "b"], M["a", "c"]
            k = abs(r)
            pos = (u + (v if r >= 0 else -v)) ** 2 / (2 * (1 + k))
            neg = (u - (v if r >= 0 else -v)) ** 2 / (2 * (1 - k))
            tail = 1 - pos - neg
            assert tail == int(extra and not trine)
            d = (int(100 * u * u), int(100 * v * v))
            z = F(mult, 60)
            Q += mult * u * u
            weighted.append((d, z, M))
            ds.add(d)
            for i in [1, 3, 5]:
                ans["mu", i] += z * k**i
            if d <= d[::-1]:
                for i in range(7):
                    ans["pos", d, i] += z * pos * k**i
                    ans["neg", d, i] += z * neg * k**i
                ans["extra", d] += z * tail
                for i in (1, 3):
                    ans["cross", d, i] += z * (u * u - v * v) * k**i
            for i in range(6):
                for j in range(6 - i):
                    for a, x in enumerate((pos, neg)):
                        for b, y in enumerate((pos, neg)):
                            ans["kernel", a, b, i, j] += z * (
                                x * y * k ** (i + j) + int(a == b == 1) * tail
                            )

    def entry(d, w):
        t = "a" + w + "a"
        # Append the state as a final root in one degree class.
        x = sum(z * prod(M[i, j] for i, j in zip(t, t[1:])) for key, z, M in weighted if key == d)
        return (x + F(1, 10) * int(d == (25, 25))) * s.one

    # Use a symmetric degree class for the extra state coordinate.
    t = {d: int(d == (25, 25)) * s.one for d in ds}
    build(s, entry, t, Q * s.one, dim=dim)
    vals = {0: F(1)}
    for key, i in s.ids.items():
        if i:
            assert key[:2] == ("four", "principal")
            vals[i] = ans[key[2:]]
            assert abs(vals[i]) <= 1

    def val(row):
        return sum(c * vals[i] for i, c in row.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for f in s.pos:
        assert val(f) >= 0
    for i, g in enumerate(s.blocks):
        M = [[val(x) for x in line] for line in g]
        den = lcm(*(x.denominator for line in M for x in line))
        psd_rank([[int(x * den) for x in line] for line in M])
    print("Q", Q, "d19", dim, "blocks", len(s.blocks), "equalities", len(s.eq))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit(False, True)
    audit(False, False)
    audit(True, False)
