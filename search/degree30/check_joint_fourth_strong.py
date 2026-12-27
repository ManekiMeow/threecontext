"""Scalar inequalities and coefficient check for the joint angle and fourth moment bound."""

from fractions import Fraction as F

from model import System

import joint_fourth


def check():
    # Compare by the tangent to the convex difference at w=11/20.
    w = F(11, 20)
    x = w * (F(1, 2) - w*w) / (1 - w)
    dw = 1 / (1 + 2*w - F(1, 2)/(1-w)**2)
    assert x == F(869, 3600) and dw == F(-810, 299)
    u = F(1, 2) + x
    g = 3*x*x / (4*w*w*(w-x))
    value = F("11.6") + g - 15*(F(1, 2) + x/2 + 9*x/(16*u))
    slope = g*(2/x - 2*dw/w + (1-dw)/(w-x)) - 15*(F(1, 2) + 9/(32*u*u))
    assert value > F(".01") and F("-1.1") < slope < 0
    assert F(".01") > F("1.1")*(F(1, 4)-x)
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
