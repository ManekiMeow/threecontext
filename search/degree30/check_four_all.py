"""Rational comparisons and independent row checks for note 136."""

from fractions import Fraction as F
from math import comb

import four_values
from model import System


def check():
    a, e = F(3, 2), F(1, 4)
    assert (3-e)**2/3 > F("2.2")+e
    assert a*a/4 == F(9, 16) < 2*(1-F(".708"))
    assert F(".708")**2 > F(".5")
    assert F(9, 16)*(F(".2")+F(9, 64)) < F(".192")
    assert 36*F(".192")/F("1.6") == F("4.32")
    assert 75*F(".192") == F("14.4")
    assert 75*F(9, 16)**2/4 < 6
    assert 4*3+72*F(1, 12) == 18
    assert 3*9+150*e == F("64.5")
    # Verify both partial derivatives after implicit differentiation of
    # r=3c(t-4c²), t=2D²+4c², a=D+c. After clearing denominators the
    # identities have degree at most three in each of D,c.
    for D in map(F, range(9, 13)):
        for c in map(F, range(4)):
            t = 2*D**2+4*c**2
            slope = 1-2*c/D
            assert 1/(4*D)-slope*c/(t-12*c*c) == 1/(4*(D+2*c))
            assert slope/(3*(t-12*c*c)) == 1/(6*D*(D+2*c))
    assert 21*a**5 < 160
    assert 4*a**3+F("4.32")+2*(18-F(45, 4)) < 32
    assert 6*a**5+max(F("14.4"), 6+2*(F("64.5")-30)) < 125
    assert 7*a**6+2*(160-50) < 300
    for z in [F("-.1"), F(".5")]:
        d = 2+4*z
        assert a**2*d <= 2+F(45, 4)*z+11*e
        assert a**4*d <= 2+30*z+37*e
        assert 4*a**5 <= 1+50*z+300*e
    for j, slope, small, large in [(4, F(45, 4), 48, 16), (6, F(30), 420, 295)]:
        gains = [3**(j-1-i) - (slope*3**(2-i)/12 if i <= 2 else 0) for i in range(j)]
        assert min(gains) > 0
        assert sum(gains[k]*(3-e)**k for k in range(j)) > small
        costs = [a**(j-2)*(2+4*z)-2-slope*z for z in [F("-.1"), F(".5")]]
        assert sum(gains) >= large + 4*max(costs)


def rows():
    s = System()
    four_values.marked(s)
    for i in s.ids.values():
        def value(*args):
            return F(i == s.ids.get(("four",) + args))

        def moment(sign, j):
            return value("frame", "u", sign, j) * 18 * (3 if sign == 2 else 2)**j

        def even(n, corrected=False):
            u = moment(0, n) + moment(1, n)
            if corrected:
                u += sum(comb(n, k)*moment(2, n-k)*(-3)**k for k in range(n))
            return u

        c = F(i == 0)
        q = 32 * value("sum", "Q")
        h = 10*value("principal", "mu", 1) - q/6 - c
        e = moment(2, 1)
        z = (moment(1, 3) - moment(0, 3))/12
        x = q - 20*c
        bounds = [
            2*c+4*h+45*z/4+32*e-even(4),
            2*c+18*h+30*z+125*e-even(6),
            c+32*h+50*z+300*e-moment(1, 7),
            2*c+4*h+45*x/4-16*e-even(4, True),
            2*c+18*h+30*x-295*e-even(6, True),
        ]
        for k, row, expected in zip([48, 2, 6, 12, 1], s.pos, bounds, strict=True):
            assert k*expected == row.get(i, 0)
    print("All five rows agree by coefficient.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
    rows()
