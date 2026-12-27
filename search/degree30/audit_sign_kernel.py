"""Standard-library audit on exact, noncommuting projection triples."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm, prod

from sign_kernel import build
from audit_h33 import psd_rank
from model import System


def audit(extra, dim, window=None, q_window=None):
    # Eight common trines plus three residual lines. For the planar
    # tail, the first two are orthogonal and the last is (3/5,4/5).
    # In 3D, the first is perpendicular to both others, of overlap 3/5.
    ans = Counter()
    s = System()
    weighted = []
    ds = set()
    for A, B, C in permutations(range(3)):
        for trine, mult in [(True, 8), (False, 1)]:

            def overlap(i, j, trine=trine):
                if i == j:
                    return F(1)
                if trine:
                    return F(-1, 2)
                if extra:
                    return F(3, 5) if min(i, j) else F(0)
                return F(3 + min(i, j), 5) if 2 in (i, j) else F(0)

            M = {
                (x, y): overlap(i, j)
                for x, i in zip("abc", (A, B, C))
                for y, j in zip("abc", (A, B, C))
            }
            u, v = M["a", "b"], M["a", "c"]
            d = (int(100 * u * u), int(100 * v * v))
            z = F(mult, 60)
            weighted.append((d, z, M))
            ds.add(d)
            if trine:
                weights = [(0, 0, F(1))]
            elif extra:
                weights = (
                    [(1, 1, F(1))] if A == 0 else [(0, F(1, 5), F(4, 5)), (2, F(4, 5), F(1, 5))]
                )
            else:
                r = overlap(A, 2) ** 2
                weights = [(0, 1, r), (1, 1, 1 - r)]
            if d <= d[::-1]:
                for a, x, p in weights:
                    for j in range(7):
                        ans["v", d, a, j] += z * p * x**j / (2 if a < 2 else 3) ** j
            for a, x, p in weights:
                for b, y, q in weights:
                    for i in range(6):
                        for j in range(6 - i):
                            ans["k", a, b, i, j] += 30 * z * p * q * x**i * y**j
    atoms = [(0, F(0), 16), (0, F(1, 5) if extra else F(1), 1), (1, F(1), 1)]
    if extra:
        atoms.append((2, F(4, 5), 1))
    if not dim:
        atoms.append((2, F(0), 9 - int(extra)))
    for a, x, n in atoms:
        eig = x - 3 if a == 2 else (-1) ** a * x
        for j in range(8):
            ans["u", a, j] += n * x**j / (18 * (2 if a < 2 else 3) ** j)
        for i in range(6):
            for j in range(6 - i):
                ans["k", a, a, i, j] -= n * (3 + eig) ** 2 * x ** (i + j) / 12
    for a in (0, 1):
        for j in range(6):
            m = j + 2
            e = sum(x * n for b, x, n in atoms if b == 2)
            v = sum(
                n * x**m * (1 if a == b else F(-1, 3 ** (j + 1))) for b, x, n in atoms if b != 2
            )
            ans["gap", a, j] = (v / m + int(a == 0) * e * F(11, 10) ** (j + 1)) / (128 * (j + 1))

    def entry(d, w):
        t = "a" + w + "a"
        u = sum(z * prod(M[i, j] for i, j in zip(t, t[1:])) for key, z, M in weighted if key == d)
        return (u + F(1, 10) * int(d == (25, 25))) * s.one

    t = {d: int(d == (25, 25)) * s.one for d in ds}
    build(s, entry, t, dim=dim, window=window, q_window=q_window)
    vals = {0: F(1)}
    for key, i in s.ids.items():
        if not i:
            continue
        if key == ("four", "sum", "Q"):
            vals[i] = F(20, 32)
            continue
        if key[:2] == ("four", "largest_negative"):
            vals[i] = F(1, 2**key[2])
            continue
        assert key[:2] == ("four", "frame")
        k = key[2:]
        val = F(ans[k])
        if k[0] == "k":
            _, a, b, h, j = k
            val /= 27 * (2 if a < 2 else 3) ** h * (2 if b < 2 else 3) ** j
        vals[i] = val
        assert abs(val) <= 1

    def val(row):
        return sum(c * vals[i] for i, c in row.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for f in s.pos:
        assert val(f) >= 0
    for g in s.blocks:
        N = [[val(x) for x in line] for line in g]
        den = lcm(*(x.denominator for line in N for x in line))
        psd_rank([[int(x * den) for x in line] for line in N])
    print("extra", extra, "d19", dim, "equalities", len(s.eq), "blocks", len(s.blocks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit(False, True)
    audit(False, False)
    audit(True, False)
    for window in [(1, 1), (F(9, 10), F(11, 10)), (1, F(3, 2))]:
        audit(False, True, window)
        audit(False, False, window)
        audit(True, False, window)
    for q_window in [(20, 20), (20, F(81, 4)), (F(199, 10), 20)]:
        audit(False, True, q_window=q_window)
