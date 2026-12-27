"""Scalar inequalities and coefficient check for the joint angle and fourth moment bound."""

from fractions import Fraction as F
from math import comb

from model import System

import joint_fourth


def check():
    # Interpolate after multiplying by the displayed denominator.
    # The numerator has degree at most nine by substitution.
    c = [30, 328, -2079, 3877, -2542, -1092, 2776, -1628, 2400, -2400]
    for i in range(10):
        w = F(50 + i, 100)
        x = w * (F(1, 2) - w**2) / (1 - w)
        lhs = 15 * (F(1, 2) + x / 2 + 9 * x / (16 * (F(1, 2) + x)))
        rhs = F("11.6") + 3 * x**2 / (4 * w**2 * (w - x))
        den = 80 * w * (1 - w) * (1 - 2 * w**3) * (2 * w**2 - 2 * w + 1)
        assert den * (rhs - lhs) == sum(a * w**j for j, a in enumerate(c))
    a = F(".55")
    t = [sum(comb(j, i) * c[j] * a ** (j - i) for j in range(i, 10)) for i in range(10)]
    assert t[0] > F(".070") and abs(t[1]) < F("2.42") and t[2] > 521
    high = [189, 2276, 7584, 16705, 17204, 9480, 2400]
    assert all(abs(x) <= b for x, b in zip(t[3:], high, strict=True))
    assert 521 - sum(b * F(".16") ** i for i, b in enumerate(high, 1)) >= 350
    assert F("2.42") ** 2 < 4 * F(".070") * 350
    assert F(".71") ** 2 > F(1, 2)
    assert F(113, 40) - F("1.4") - F("1.1") * F(9, 16) >= F(".8")

    assert F("13.3125") * F(".75") / F("2.8") > F("2.425")
    assert F("13.3125") * F("2.05") / F("2.8") > F(".1625")
    assert F(113, 40) - F("1.2") - F(".6") == F("1.025")
    assert F(".15") ** 2 > F(".4") ** 3 / 3
    assert F(".707") ** 2 < F(1, 2)
    assert F(".707") + 1 > F("1.7")
    assert F(".707") * F("1.707") > F("1.2")
    assert F("1.7") * F("2.414") > 4
    z = F(".1")
    assert F("21.39375") == 15 * F("1.90625") - F("7.2")
    assert z * (F("21.39375") - 24 * z) < F("1.9")
    assert 26 > 12 + F("8.6") * F("1.6")

    for dim in [True, False]:
        s = System()
        joint_fourth.apply(s, dim=dim)
        (cut,) = s.pos
        expected = {0: 28775}
        for name, coefficient in zip("DCQ", [-680, -1280, -816], strict=True):
            expected[s.ids["four", "sum", name]] = coefficient * 32
        if not dim:
            expected[s.ids["four", "frame", "u", 2, 1]] = -720 * 54
            expected[s.ids["four", "frame", "u", 2, 2]] = 120 * 162
        assert cut == expected
    for q, d, b in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)]:
        x = q - 20
        a = d + 2 * b + 2 * x - F(77, 4)
        assert 135 + 464 * x - 640 * a - 40 * d == 28775 - 680 * d - 1280 * b - 816 * q
    print("Joint angle and fourth moment bound checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
