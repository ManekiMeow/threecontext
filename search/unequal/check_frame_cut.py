"""Exact polynomial and word checks for the two-tens frame inequality."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb

from joint_spectral import FRAME_POLYNOMIAL, expand


def certify(p, a, b, depth=0):
    """Cover [a,b] by intervals with nonnegative transformed coefficients."""
    n = len(p) - 1
    coeff = [0] * (n + 1)
    # (1+x)^n p((a+b x)/(1+x))
    for k, c in enumerate(p):
        for i in range(k + 1):
            t = c * comb(k, i) * a ** (k - i) * b**i
            for j in range(n - k + 1):
                coeff[i + j] += t * comb(n - k, j)
    if min(coeff) >= 0:
        return 1
    assert depth < 16, (p, a, b, coeff)
    m = (a + b) / 2
    return certify(p, a, m, depth + 1) + certify(p, m, b, depth + 1)


def check(p):
    def poly(a, b, c, d=0):
        q = [-x for x in p]
        q[0] += a
        q[2] += b
        r = [3 * x + y for x, y in zip(q + [0], [0] + q)]
        r[0] += c
        r[1] += d
        return r

    l, h = Q(-27, 10), Q(11, 10)
    r = poly(122, 57, 0)
    cases = [
        (poly(122, 57, -364), Q(-2), Q(0)),
        (poly(122, 57, -364), Q(0), h),
        (poly(122, 57, -412), l, Q(-1)),
        ([5 * r[0] + 1] + [5 * z for z in r[1:]], Q(-3), Q(-1)),
        (poly(159, 1500, -3372), Q(-2), Q(-1)),
        (poly(159, 1500, -477), Q(-2), Q(0)),
        (poly(159, 1500, -477), Q(0), h),
        (poly(159, 1500, 5442, -11914), Q(0), Q(1)),
        (poly(159, 1500, 5442, -11914), Q(1), h),
        (poly(159, 1500, -3 * 11914, -11914), Q(-3), l),
    ]
    print("Subintervals", [certify(*q) for q in cases])
    for surplus in (1, 2):

        def twice_base(a, b, surplus=surplus):
            return 2 * (a * (27 + surplus) + b * (3 + surplus))

        low = 18 * 364 + surplus * 412 - Q(9, 5)
        high = 16 * 477 - 2 * 5442 + 11914 * 2 + (surplus - 1) * 3372
        bound = 2 * (191 - 27 * surplus)
        assert twice_base(122, 57) - low < bound
        assert twice_base(159, 1500) - high == bound
        assert (
            4 * sum(p) + (surplus - 1) * sum((-1) ** i * x for i, x in enumerate(p))
            == bound // 2
        )


def check_words(p):
    """Direct binomial expansion and reduction, independent of the recurrence."""
    coeff = Counter()
    for k, x in enumerate(p):
        for n in range(k + 1):
            scale = x * comb(k, n) * (-3) ** (k - n) * 2**n
            for w in product("abc", repeat=n):
                u = "".join(c for i, c in enumerate(w) if not i or c != w[i - 1]).strip(
                    "a"
                )
                coeff[min(u, u[::-1])] += scale
    assert {u: x for u, x in coeff.items() if x} == dict(expand(p))
    print("Reduced words", len(expand(p)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    check(FRAME_POLYNOMIAL)
    check_words(FRAME_POLYNOMIAL)
