"""Exact comparisons in the uniform lower bound for two tens."""

from fractions import Fraction as Q
from tt_principal_top import upper_root


def check():
    x = Q(6, 5)
    b = 2
    c = 6 * x / (x + 4)
    u = 2 * x * (b + c - 1) - (1 + x) * x * x
    v = (1 + x) ** 2 - 2 * x * c
    t = c * (2 - c)
    assert (u, v, t) == (Q(4152, 1625), Q(493, 325), Q(144, 169))
    u4 = 2 * (upper_root(Q(12, 9)) + 3 * upper_root(Q(8, 9)))
    assert (u4 - 7) ** 2 < Q(".934")
    K = Q(".00432")
    h = Q(".047")
    assert K * 54 / 5 < h and K * 9 / (1 - h) < Q(".041")
    assert (3 - Q(".041")) * u + v * (1 - Q(".051")) > 9
    assert h < Q(1, 21) and 9 * (h + 3 * K) / (1 - h) < Q(5, 6)
    assert v > t
    assert (3 - h) * u + v * Q(5, 6) + t * (Q(1, 6) + Q(".066")) > 9
    s = Q(1, 50000)
    w = Q(".004473")
    assert w * w > s
    assert Q(2, 9) + s + 2 * w < Q(".482") ** 2
    assert s + Q(".964") * w < Q(".00434")
    assert Q(2, 9) + Q(".00434") < Q(".48") ** 2
    assert s + Q(".96") * w < K
    for d in range(4, 9):
        a, b, c = 320 * (9 - d), 40 * (12 - 2 * d) - 296, 40 * (d - 3) - 37
        assert a > 0 and b * b < 4 * a * c
    error = 9 * s + (Q(".48") * 9 * upper_root(Q(40)) + 10 + 2 * upper_root(Q(810, 32))) * w
    assert error < Q(1, 4)
    print("verified 1/50000, one-side error below", error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
