"""Exact scalar, coefficient and support checks for Theorems 3.48bn-bo."""

from fractions import Fraction as F
from unittest.mock import patch

import audit_overlap
import audit_sign_kernel
import check_fifth_pair
import marked_cap
from model import System


def cap():
    audit_overlap.main()
    r = F(17, 400)
    assert r / 4 < F(4, 375)
    assert 0 < r < F(1, 4) and r < (F(1, 4) - r)**2
    t = 4 * (18 + 2 * r) - 78
    assert t == -F("5.66")
    assert 6 / (9 + t) < F("1.8")
    assert 9 * F("1.75") + t * F("1.7") > 6
    # Degree <= 3 in each variable. The correction for a marked value n.
    for m in map(F, range(4)):
        for n in map(F, range(4)):
            assert m * n * (6 - n) + n * (3 - n)**2 == n * (9 + (m - n) * (6 - n))
    b = F("1.25")
    assert b**2 * (3 - b) > 2
    assert 2 * (b + F("1.3")) < F("5.9")
    rem = t + 9 - 2 * b**2
    assert rem == F(".215") < F(".47")**2
    assert 2 * b**2 * (3 - b) + rem * (3 - F(".47")) > 6
    left = F(".7")
    assert (27 - 9*left + left**2) / 12 >= F(60, 49)
    for e in [left, F(3, 2)]:
        assert 4 - 12*e + 5*e**2 - 2*e**3/3 <= 3 - 240*e/49
    for e in [F(3, 2), F(7, 4)]:
        assert 6/e - 9 <= 3 - 240*e/49
    print("Overlap and marked cap verified")


def L(m):
    return 423*m/32 - 147*m**2/16 + 37*m**3/12 - m**4/2 + m**5/32


def fifth():
    check_fifth_pair.check()
    assert F("2.73")**2 / 3 > F("2.47")
    for b, divisor in [(F(".45"), 16), (F(".40"), 12)]:
        assert b**2 * (2*b - F(".5")) / divisor >= F(1, 250)
    for left, lower in [(F(".27"), 2), (F(".7"), F(21, 8)), (F(".32"), F(9, 4))]:
        for e in [left, F("1.75")]:
            assert e * (3 - e)**2 > lower
    assert F(3, 4) * (F(1, 2) - F(21, 8)/12) * 2 == F(3, 4)**3
    assert F(5, 6) - F(3, 2) * (F(5, 12) - F(1, 54)) * F(20, 11) < 0
    assert F(5, 9) > F(".36")**2 + F(".36") / 2
    assert F(8, 125) - F(5, 144) > F(6, 250)

    def R(z):
        return (35701*z**3 + 19511*(z*z - F(1, 3)))/58450 - z**5 - z**4/2 + F(8, 125)

    gain = F(19511, 58450 * 12)
    w = F(57, 1169)
    # Interpolate in z, y and P, of degrees at most 5, 1 and 1.
    for z in map(F, range(6)):
        for y in map(F, range(2)):
            for p in map(F, range(2)):
                M = F(1, 3) + y - z*z - (p - 2)/12

                def bound(b):
                    return ((3*b*b - b)*(z**3 - 3*y/2) - b*b*(2*b - F(1, 2))*M
                            - z**5 - z**4/2 + 5*y/4 + F(8, 125))

                mix = w * bound(F(3, 5)) + (1 - w) * bound(F(13, 20))
                assert mix == R(z) + gain * (p - 2)
    assert gain > F(1, 250)
    assert min(R(F(".36")), R(F(".72"))) > F(".01") > F(2, 250)
    assert min(R(F(".72")), R(F(".75"))) > F(".00266")
    assert F(".00266") + gain/4 > F(9, 4*250)
    assert (F(".75") - F(2, 12) + F(".32")/4) * 3/4 < F(".72")**2
    for m in map(F, range(6)):
        b, a = F(3, 2), (3 - m)/2
        assert L(m) == b**5 - a**5 + (b**4 - a**4)/2 - 5*(b**3 - a**3)/6
        assert 2*L(m) == m*(F(39, 8) + 13*a/4 + 13*a*a/6 + 2*a**3 + a**4)
    m = F(7, 4)
    assert L(m)/m + (3 - m)**2/250 == F(516463, 122880) > F(21, 5)
    print("Fifth certificate and correction verified")


def rows():
    s = System()
    marked_cap.apply(s, dim=True)
    assert len(s.ids) == 1 and not (s.eq or s.pos or s.blocks)
    marked_cap.apply(s)
    assert len(s.blocks) == 3 and not any(k[:2] == ("four", "angle_gap") for k in s.ids)
    s = System()
    marked_cap.apply(s, joint=True)
    assert len(s.pos) == 5 and [len(a) for a in s.blocks] == [4, 6, 3, 3, 3]
    assert all(type(c) is int for row in s.pos for c in row.values())
    for key, i in s.ids.items():
        def val(*args):
            return F(i == s.ids.get(("four",) + args))

        def M(j):
            return 18 * 3**j * val("frame", "u", 2, j)

        def U(j):
            return 18 * val("frame", "u", 1, j)

        def V(j):
            return 18 * val("frame", "u", 0, j)

        unit = F(i == 0)
        Q = 32 * val("sum", "Q")
        mu = 10 * val("principal", "mu", 1)
        h = unit/4 - ((Q - 6*unit)/6 - mu + 9*unit/4)
        y = 2*(U(3) - V(3))/3
        P = 9*M(1) - 6*M(2) + M(3)
        B = V(5) - U(5) - (U(4) + V(4))/2 + 5*y/4 + 5*h/12 + 8*unit/125
        assert [row.get(i, 0) for row in s.pos] == [
            200*(Q - (18 + F(17, 200))*unit), 7*unit - 4*M(1),
            196*(F(81, 4)*unit - Q - 60*M(1)/49), 9000*(B - P/250), 2*unit - M(1)
        ], key
        for j, row in enumerate(s.blocks[0]):
            for k, entry in enumerate(row):
                assert entry.get(i, 0) == 7*M(j + k) - 4*M(j + k + 1)
    print("Five linear rows and the graph-specific support matrix verified")


def intervals():
    # Test the two angle branches on individual atoms. Each matrix entry
    # is a polynomial of degree at most six in each coordinate.
    s = System()
    marked_cap.angle(s)
    for sign in [0, 1]:
        for d in (F(i, 6) for i in range(7)):
            a = 1 - (-1)**sign * d
            for m in (F(i, 3) for i in range(7)):
                vals = {0: F(1)}
                for key, idx in s.ids.items():
                    if idx == 0:
                        continue
                    if key[1] == "angle_gap":
                        _, _, branch, j = key
                        vals[idx] = int(sign == branch) * d**j / 9
                    else:
                        _, _, _, branch, j = key
                        assert branch == 2
                        vals[idx] = m**j / (18 * 3**j)

                def integral(k):
                    return 60*(a**(k+1) - m**(k+1))/(k+1)

                for hi, block in enumerate(s.blocks):
                    for i, row in enumerate(block):
                        for j, entry in enumerate(row):
                            k = i+j
                            expected = integral(k+1)
                            if hi:
                                expected = 10*(2*integral(k) - expected)
                            assert sum(vals[x]*c for x, c in entry.items()) == expected

    # Check the two bivariate polynomials on individual atoms. The second
    # kernel is symmetric and uses the average of both orientations.
    s = System()
    marked_cap.support(s)
    for m in (F(i, 3) for i in range(6)):
        for n in (F(i, 3) for i in range(6)):
            vals = {0: F(1)}
            for key, idx in s.ids.items():
                if idx == 0 or key[2] != "k":
                    continue
                _, _, _, branch, other, i, j = key
                assert other == 2
                if branch == 1:
                    vals[idx] = m**i*n**j / (27*2**i*3**j)
                else:
                    vals[idx] = (m**i*n**j + n**i*m**j) / (54*3**(i+j))
            for h, block in enumerate(s.blocks):
                keys = [(i, j) for i in range(3-h) for j in range(3-h-i)]
                for (i, j), row in zip(keys, block):
                    for (k, l), entry in zip(keys, row):
                        a, b = i+k, j+l
                        expected = (3-m-n)*m**a*n**b
                        if h:
                            expected = (2-m-n)*(m-n)**2*(m**a*n**b+n**a*m**b)/2
                        assert sum(vals[x]*c for x, c in entry.items()) == expected
    print("Four support matrices verified as polynomials")


def projections():
    original = audit_sign_kernel.build

    def build(s, entry, t, **kwargs):
        original(s, entry, t, **kwargs)
        size = len(s.ids)
        marked_cap.support(s)
        assert len(s.ids) == size

    with patch.object(audit_sign_kernel, "build", build):
        for extra in [False, True]:
            audit_sign_kernel.audit(extra, False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    cap()
    fifth()
    rows()
    intervals()
    projections()
