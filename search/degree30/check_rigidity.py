"""Verify the scalar comparisons for the deficit floor, using exact rationals."""
from fractions import Fraction as F


def check():
    e, d = F(".0001"), F(".043")
    assert d**2 > (18+3*d)*e
    assert 1-4*(1-e)/(6+d)<F(".34")
    assert F("1.6")**2>(54+3*F("1.6"))*d
    assert 2-2*e>F("1.99")
    assert (2-2*e-F("1.6"))/9>F(".044")
    assert (1-d)/(9*(9+F("1.6")))>F(".01")
    assert F(".209")**2<F(".044")
    assert F(".499")**2<(1-e)/4
    a = F(".499")-F(".025")/F(".209")
    assert a>0 and a*a/F(".34")>F(".42")
    assert (3*F("1.99")-F("2.25"))/100+F(".15")*F(".044")>d
    assert (F("1.5")**2*e)/(1-e)<F(".016")**2
    assert (6-d)/9*((F(".5")-d)/3)**2>F(".12")**2
    assert 2*d/9<F(".1")**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
    print("Deficit floor checks passed")
