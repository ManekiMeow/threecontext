"""Rational comparisons for the largest principal cosine in TT_PRINCIPAL_TOP.md."""

from fractions import Fraction as Q
from math import isqrt


def upper_root(x):
    """Strict upper bound with denominator 10^8."""
    scale = 10**8
    return Q(isqrt(scale * scale * x.numerator // x.denominator) + 1, scale)


def trace_cap(n):
    if n == 0:
        return Q(0)
    return upper_root(Q(n + 8, 9)) + (n - 1) * upper_root(Q(8, 9))


def check():
    e = Q(1, 30000)
    assert 5 * e + upper_root(4 * e * (1 + 4 * e)) < Q(1, 50)
    assert 1 - 9 * Q(2209, 23425) > Q(53, 1000)
    a, b = Q(472, 1000), Q(83, 100)
    assert a**2 >= Q(2, 9) + 4 * e and 2 * a * b >= Q(7, 9)
    rows = [(53, 1155, 218), (39, 817, 185), (35, 667, 175)]
    for k, (l0, u0, v0) in enumerate(rows, 1):
        lower, u, v = Q(l0, 1000), Q(u0, 100000), Q(v0, 1000)
        for m in range(7 if k == 3 else k + 1):
            t = trace_cap(m) + trace_cap(6 - m) - 5
            assert t >= 0 and 1 - t**2 > lower
        assert u**2 >= 4 * e / k and (v + upper_root(4 * e)) ** 2 <= lower
        c = lower / 9 - e - u**2 - a * u
        j = lower / 9 + b * u
        w = (1 + v) * u
        assert v**2 > j
        margin = c - j * w**2 / (v**2 - j)
        assert margin > Q(1, 10000)
        print(k, "margin", margin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
