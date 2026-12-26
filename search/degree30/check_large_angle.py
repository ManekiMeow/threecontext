"""Scalar comparisons in 121-large-angle.md by exact rationals."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")

R = Q(4, 15)
a = Q(9, 200)
t = Q(1, 10)


def cap(x, r=R):
    return 3 - 9 * (1 - x) / (1 - x + r * (8 + x))


def F(x):
    return 3 + cap(x, R * R)


def D0(x):
    return R + (1 - R) * (1 - x) / 9 - (1 - x) / 3


assert R + (1 - R) / 9 < Q(9, 20)
assert F(t) < 1 and cap(t) <= Q(9, 25)
for x in [Q(0), t]:
    assert cap(x) - 2 * x <= Q(4, 25)
    assert D0(x) == (2 + 34 * x) / 135
for x, b in ((Q(9, 25), 3), (Q(4, 25), Q(13, 5))):
    assert F(Q(0)) <= Q(4, 15) and F(x) <= Q(4, 15) + b * x
assert R / 9 > (1 - R) ** 2 / 27
assert (1 - R) ** 2 * (1 - a) * (Q(6, 5) - 2 * a) / 81 > R * D0(a)
assert Q(4, 5) + Q(13, 5) * Q(9, 25) < Q(9, 5)
assert (1 - R) ** 2 * Q(6, 5) / 18 > R * (8 * R - 2)
assert R * (1 - R) > (1 - R) ** 2 * Q(16, 5) / 18
s = Q(5, 9) + 1 / (9 * R)
slope = Q(1, 9) + 1 / (36 * R)
assert (1 - s) / slope == Q(4, 31) and 1 / slope == Q(144, 31)
assert Q(4, 31) < 3 * a and Q(160, 31) < 9
assert Q(4, 31) + Q(144, 31) * a / (1 - a) < Q(1, 2)
assert Q(144, 31) / (1 - a) < 5 and 5 * a < Q(11, 31)
print("All large-angle comparisons passed")
