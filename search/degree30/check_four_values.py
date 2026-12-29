"""Exact scalar comparisons and matrix row checks for note 131."""

from fractions import Fraction as F
from math import comb

import four_values
from model import System


def bernstein(f, degree, a, b):
    """Recover power coefficients on [0,1] by forward differences, then change basis."""
    vals = [f(a + j * (b - a) / degree) for j in range(degree + 1)]
    power = [F(0)] * len(vals)
    basis = [F(1)]
    for k in range(degree + 1):
        for j, v in enumerate(basis):
            power[j] += v * vals[0] * degree**j
        vals = [y - x for x, y in zip(vals, vals[1:])]
        basis = [(x - k * y) / (k + 1) for x, y in zip([F(0)] + basis, basis + [F(0)])]
    return [
        sum(power[j] * F(comb(k, j), comb(degree, j)) for j in range(k + 1))
        for k in range(degree + 1)
    ]


def certify(f, degree, a, b, depth=8):
    if min(bernstein(f, degree, a, b)) >= 0:
        return 1
    assert depth
    c = (a + b) / 2
    return certify(f, degree, a, c, depth - 1) + certify(f, degree, c, b, depth - 1)


def spread(r, sign, j):
    den = 1 - sign * r
    y = r * (F(1, 2) - r * r) / den
    if j == 4:
        # x = sign*y, h/y >= (1/r-sign)/2.
        f = 2 * (1 - sign * r) + F(13, 4) * sign * r
        return den**2 * ((1 + 2 * sign * y) * f - r * y * (26 + 16 * sign * y))
    if j == 6:
        return den**2 * (9 * (1 - sign * r) + 18 * sign * r - r * y * (99 + 16 * sign * y))
    assert j == 7 and sign == -1
    return den * (16 * (1 + r) - 38 * r - 36 * r * y)


def seventh(c):
    # Positive x. Clear the denominators of the two tangent bounds.
    x = c * (F(1, 2) - c * c) / (1 - c)
    a = 1 + c + x - c * c
    r = (F(17, 12) + 4 * x / 3 - c * c - c) / 2
    return (1 - c) ** 8 * (r * (1 + 34 * x - a**7) + 16 * x)


def check():
    # Identities for the comparison quartet, interpolated as polynomials
    # in d and c of degree at most six in each indeterminate.
    for d in map(F, range(1, 8)):
        for c in map(F, range(7)):

            def power(j):
                return (d + c) ** j + (c - d) ** j + 2 * (-c) ** j

            u, r = 2 * d**2 + 4 * c**2, 6 * c * d**2
            assert power(1) == 0 and power(2) == u and power(3) == r
            assert power(4) == u**2 / 2 + 2 * c**2 * u - 12 * c**4
            assert 4 * u * power(4) + c**2 * (u - 12 * c**2) ** 2 == 2 * u**3 + r**2
            assert power(6) == 3 * u * power(4) / 4 - u**3 / 8 + r**2 / 3
    for sign in (-1, 1):
        for j in ([4, 6, 7] if sign < 0 else [4, 6]):
            # y only needs to be nonnegative up to 1/sqrt(2).
            n = certify(lambda r: spread(r, sign, j), {4: 7, 6: 7, 7: 4}[j], F(0), F(71, 100))
            print("spread", sign, j, n)
    # a has numerator of degree 2 since x-c²=c(1/2-c)/(1-c).
    print("seventh", certify(seventh, 17, F(0), F(1, 2)))
    assert F(71, 100) ** 2 > F(1, 2)

    # Enlarging compressed projections. All quantities in E units.
    assert F(5, 4) > 1 and F(2, 5) * (F(3, 2) + 1) == 1
    assert F(11, 20) + F(2, 5) < 1
    assert 2 * F(11, 20) * F(2, 5) + F(2, 5) ** 2 == F(3, 5)
    assert F(7, 2) - 4 * F(3, 4) ** 3 * F(2, 5) - F(8, 5) - F(9, 8) == F(1, 10)


def rows():
    s = System()
    four_values.apply(s)
    for x, h in [(F(0), F(0)), (F(1, 4), F(1, 8)), (F(-1, 20), F(1, 8))]:
        for z in range(6):

            def value(k):
                if k[0] == "moment":
                    return F(1)
                if k == ("four", "sum", "Q"):
                    return (20 + x) / 32
                if k == ("four", "principal", "mu", 1):
                    return (1 + (20 + x) / 6 + h) / 10
                _, _, _, sign, j = k
                return F(int(z == {4: 0, 6: 2, 7: 4}[j] + sign), 18 * 2**j)

            v = {i: value(k) for k, i in s.ids.items()}
            lhs = [sum(v[i] * y for i, y in f.items()) for f in s.pos]
            assert lhs == [
                12 * (2 + 4 * h + F(45, 4) * x - int(z in (0, 1))),
                2 + 3 * 6 * h + 30 * x - int(z in (2, 3)),
                3 * (1 + 32 * h + 50 * x - int(z == 5)),
            ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
    rows()
    print("All four-value checks passed")
