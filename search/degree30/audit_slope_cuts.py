"""Verify the moments and the coefficients in slope_cuts by trace identities."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations

from audit_commute import C, D, L, P, Poly, Q, S, cyclic, norm
from model import System
from slope_cuts import apply


def trace(x):
    out = defaultdict(Fraction)
    for w, c in x.items():
        w = cyclic(w)
        if len(w) != 1:
            out[w] += c
    return {w: c for w, c in out.items() if c}


def assert_zero(x):
    # For virtual trace, tr I=18. Impose 3t+r=6 by eliminating tr abc.
    r = trace(x)
    alpha = r.get("abc", 0) / 3
    assert not trace(x - alpha * (3 * S**2 + S**3 - Q(1, 3)))


def main():
    QQ = Q(1, 3) + sum(P[i] * P[j] for i, j in permutations(range(3), 2))
    CC = Q(1, 3) + sum(P[i] * P[j] * P[k] * P[j] for i, j, k in permutations(range(3)))
    XX = Q(1, 6) + Q(1, 2) * sum(
        P[i] * P[j] * P[k] * P[j] * P[k] for i, j, k in permutations(range(3))
    )
    M = sum(norm(x) for x in C)
    t = S**2
    assert_zero(4 * QQ - Q(78, 18) - t)
    assert_zero(16 * QQ + Q(12, 18) - 32 * (D + CC) - M)
    assert_zero(16 * (D + 2 * CC) - 4 * QQ - Q(228, 18) - 3 * S**3 - S**4)
    assert_zero(2 * (160 * XX - 16 * (D + 2 * CC) + 8 * QQ - Q(207, 18)) - 3 * S**4 - S**5)
    sys = System()
    basis = {0: Poly.cast(Q(1, 18))}
    args = []
    for i, x in enumerate((D, QQ, CC, XX), 1):
        a = sys.var("scalar", i)
        args.append(a)
        basis[i] = x
    apply(sys, args[0], args[1], True, args[2], args[3])

    def test(g, want, factor):
        for i, row in enumerate(g):
            for j, f in enumerate(row):
                assert all(isinstance(a, int) for a in f.values())
                value = sum((c * basis[v] for v, c in f.items()), Poly())
                assert_zero(value - factor * want[i][j])

    for g, k, rho in zip(
        sys.blocks,
        [Q(2), Q(0), Q(22), Q(-1, 8)],
        [Q(1, 8), Q(221, 8640), Q(239, 30000), Q(1, 128)],
        strict=True,
    ):
        if k == 2:
            w = Q(7, 144) * (3 + S)
        elif k == 22:
            w = Q(2, 15) - Q(4, 45) * S
        else:
            w = Q(2, 15) + Q(4, 45) * S
        alpha = Q(1, 8) + (11 - k) / 216 * S
        slack = Q(22, 18) + k * (S**2 - Q(2, 18)) - 16 * D - rho * M
        expected = [[0] * len(g) for row in g]
        for j in range(2):
            for l in range(2):
                expected[j][l] = w * S ** (j + l)
                if k != 2:
                    expected[j + 2][l + 2] = alpha * S ** (j + l)
            expected[j][-1] = expected[-1][j] = w * S**j * L
            if k != 2:
                expected[j + 2][-1] = expected[-1][j + 2] = alpha * S**j * (S - S**3)
        expected[-1][-1] = slack
        factor = Q(g[0][0][0]) / trace(w)[""] / 18
        test(g, expected, factor)
    print("Four cyclic identities and all four weighted Gram block coefficients passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
