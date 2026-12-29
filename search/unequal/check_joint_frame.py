"""Check the second frame polynomial on all intervals by exact arithmetic."""

from fractions import Fraction as Q
from joint_frame import POLYNOMIAL
from check_frame_cut import certify, check_words


def test(a, b, lo, hi, base, slope=0):
    q = [-x for x in POLYNOMIAL]
    q[0] += a
    q[2] += b
    p = [3 * x + y for x, y in zip(q + [0], [0] + q)]
    p[0] -= base
    p[1] -= slope
    return certify(p, Q(lo), Q(hi))


def check():
    l, h = Q(-27, 10), Q(11, 10)
    r = [
        test(40, 31, -2, 1, Q(231, 2)),
        test(40, 31, l, -1, 120),
        test(40, 31, -3, -1, Q(-1, 20)),
        test(87, 76, -2, 0, 261),
        test(87, 76, 0, h, 261),
        test(87, 76, -2, 0, Q(1299, 5), -28),
        test(87, 76, 1, h, 449, -28),
        test(87, 76, l, -1, Q(2759, 10), -28),
        test(87, 76, -3, -1, 0),
        test(87, 900, -2, 0, 261),
        test(87, 900, 0, h, 261),
        test(87, 900, 0, 1, -3170, 6970),
        test(87, 900, 1, h, -3170, 6970),
        test(87, 900, -3, l, 3 * 6970, 6970),
        test(87, 900, -2, -1, 1952),
    ]
    print("Subintervals", r)
    for k in (1, 2):

        def target(a, b, k=k):
            return 2 * (a * (27 + k) + b * (3 + k) - (148 + 11 * (k - 1)))

        assert 18 * Q(231, 2) + 120 * k - 9 * Q(1, 20) > target(40, 31)
        assert 14 * 261 + 3 * Q(1299, 5) + 449 + k * Q(2759, 10) + 28 * k > target(87, 76)
        assert 16 * 261 - 2 * 3170 + 6970 * 2 + (k - 1) * 1952 == target(87, 900)
        assert 4 * sum(POLYNOMIAL) + (k - 1) * sum(
            (-1) ** i * x for i, x in enumerate(POLYNOMIAL)
        ) == 148 + 11 * (k - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
    check_words(POLYNOMIAL)
