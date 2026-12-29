"""Exact scalar comparisons for the disjoint-list principal cosine bound."""

from fractions import Fraction as Q
from math import isqrt

from tt_principal_top import trace_cap, upper_root


def lower_root(x):
    return Q(isqrt(10**16 * x.numerator // x.denominator), 10**8)


def check():
    e, t, f = Q(1, 5000), Q(283, 10000), Q(41, 1000)
    assert t**2 > 4 * e and (t * (2 + t)) ** 2 < 2 * f**2
    for m in range(6):
        z = trace_cap(m) + trace_cap(5 - m) - 4
        assert z > 0 and 1 - z**2 > Q(15, 100) ** 2
    assert 5 * e + t * upper_root(1 + 4 * e) < Q(3, 100)
    assert Q(85, 100) ** 2 < 1 - 9 * Q(3, 100)
    assert Q(1, 50) + (Q(85, 100) - t) ** 2 * (Q(15, 100) - t) ** 2 > Q(3, 100)

    a, b, d = Q(473, 1000), Q(83, 100), Q(142, 100)
    assert a**2 >= Q(2, 9) + 4 * t**2 / 3
    assert 2 * a * b >= Q(7, 9) and 2 * a * d >= Q(4, 3)
    for k, l0, u0 in [(1, 130, 283), (2, 90, 200), (4, 64, 142)]:
        l, u = Q(l0, 1000), Q(u0, 10000)
        assert 4 * e / k <= u**2 <= t**2
        g = (lower_root(l) - t) ** 2 - e
        c, j = l / 9 - u**2 - a * u, l / 9 + b * u
        assert lower_root(l) > t and g > j
        margin = c + g * u**2 - (2 * g * u + d * u**2) ** 2 / (4 * (g - j))
        assert margin > Q(1, 20000)
        print("High count", k, "minimum scalar margin", margin)

    l, l2 = Q(13, 100), Q(9, 100)
    assert 1 - 9 * Q(2209, 23425) > l and 1 - 9 * Q(1, 25) > l
    assert 5 * (1 - l) > 4
    assert lower_root(1 - l) / 9 > (upper_root(l) + t) ** 2 / 2 + f / 3
    assert lower_root((1 - l) * (2 - l)) / 9 > (
        (upper_root(l) + t) * (upper_root(l2) + t) + f / 3
    )
    for n, low, high in [(5, 0, 110), (5, 110, 130), (4, 0, 90), (3, 0, 64)]:
        v, l = (2 + Q(low, 1000)) / 9, Q(high, 1000)
        margin = lower_root((n - l) * v / 9) - (upper_root(l) + t) * upper_root(
            1 - v
        ) - f / 3
        assert margin > Q(1, 500)
        print("Missed triples", n, "minimum disjoint margin", margin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
