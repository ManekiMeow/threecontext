"""Scalar bounds and exact assembly check for the paired moment lines."""

from fractions import Fraction as F

from model import System

import angle_line


def inequalities():
    # The unmarked range and cost of compressing to dimension eighteen.
    lim = F(7, 10)
    p = (3 - lim) ** 2
    assert F(11, 112) < F(1, 10)
    assert F(8, 9) * F(11, 10) * F(3, 4) == F(11, 15)
    assert 12 * F(11, 112) == F(11, 15) * (2 - 4 * F(11, 112))
    assert p / 3 >= 1 + F(3, 4)
    assert (F("2.2") + lim - p / 3) / 8 < F(".15")
    assert (F("1.1") + lim) ** 2 / 4 == F(".81")
    r = F(".708")
    assert r**2 > F(".5")
    assert 2 * r / (1 - r) < 5 and 2 * r / (1 + r) < F(5, 6)
    assert (F(".81") + F(".3") * r) / (1 - r) < 6
    assert F(".3") * r / (1 + r) < 1
    a = F(9, 32)
    R = F(".64") + (F(".0452") - F(".165") * a) / F(".64")
    assert F(".64") ** 2 == F(".5") - 2 * F(".0452")
    assert R * (1 + 2 * a) < 1
    assert 2 * R - F(".165") * (1 + 2 * a) / F(".64") - F(5, 6) * (F(".81") + F(".3") * R) > 0

    # Chord endpoints in increasing z. Square roots are rounded up.
    for z in map(F, ["-.1", "0", ".165", ".192", ".195", ".20", ".25"]):
        d = 2 + 4 * z
        H = max(z / 5, -6 * z / 5)
        if z > F(".165"):
            H = a * z
        m4 = 2 + 9 * H + 12 * z
        m6 = 2 + 27 * H + 31 * z
        u7 = 1 + 38 * H + 54 * z
        c = 3 * d / 4
        if z <= F(".192"):
            assert (d**2 + 144 * z**2 / d) / 2 <= m4
        if z >= F(".192"):
            assert 5 * d**2 / 8 <= m4
        if z <= F(".195"):
            assert d**3 / 4 + 108 * z**2 <= m6
        if z >= F(".195"):
            # c^(3/2)-12z decreases to 3/8.
            assert 9 * c**2 < 64 * c and (12 * z) ** 2 <= c**3
            bound = ceil_sqrt(c**3)
            assert c**3 + (bound - 12 * z) ** 2 <= m6
        rad = d**3 / 2 + 72 * z**2
        if z <= 0:
            assert rad <= 4 and (1 + 6 * z) ** 7 <= u7**3
        if 0 <= z <= F(".2"):
            assert ((ceil_sqrt(rad) + 12 * z) / 2) ** 7 <= u7**3
        if z >= F(".2"):
            assert c**7 <= u7**2

    for z in [F(-1, 10), F(1, 2)]:
        H = F(6, 5) * lim
        d = 2 + 4 * z
        a = F(3, 2)
        assert H >= max(z / 5, -6 * z / 5)
        assert a**2 * d <= 2 + 9 * H + 12 * z
        assert a**4 * d <= 2 + 27 * H + 31 * z
        assert a**5 * d <= 1 + 38 * H + 54 * z
    assert 18 - 9 * F(6, 5) == F(36, 5)
    assert 9 * (27 - F(31, 12)) - 27 * F(6, 5) == F(3747, 20)


def ceil_sqrt(x):
    from math import isqrt

    n = 10**6
    a = F(isqrt(x * n * n // 1), n)
    if a * a < x:
        a += F(1, n)
    assert a * a >= x
    return a


def audit(dim):
    # Compare each integer form coefficient by coefficient against the
    # formulas using all scalar moment coordinates as independent inputs.
    s = System()
    angle_line.apply(s, dim=dim)
    assert len(s.pos) == 5
    for target in range(len(s.ids)):

        def val(key, target=target):
            return F(s.ids[key] == target)

        def moment(side, j):
            return 18 * 2**j * val(("four", "frame", "u", side, j))

        unit = val(("moment", (), (), ()))
        Q = 32 * val(("four", "sum", "Q"))
        mu1 = 10 * val(("four", "principal", "mu", 1))
        q = Q / 6 - unit - mu1 + 9 * unit / 4
        e = F(0) if dim else 54 * val(("four", "frame", "u", 2, 1))
        H = unit / 4 - q + 6 * e / 5
        z = (moment(1, 3) - moment(0, 3)) / 12
        lines = [
            5 * H - z,
            5 * H + 6 * z,
            2 * unit + 9 * H + 12 * z - moment(1, 4) - moment(0, 4),
            2 * unit + 27 * H + 31 * z - moment(1, 6) - moment(0, 6),
            unit + 38 * H + 54 * z - moment(1, 7),
        ]
        for row, expected in zip(s.pos, lines):
            assert row.get(target, 0) == 60 * expected


def endpoint(upper):
    # Projection spectra, not configurations of thirty events. At the
    # upper endpoint the spread is 1/2, so dropping r^2/2 fails here.
    s = System()
    angle_line.apply(s, dim=True)
    data = {0: F(1)}
    Q = F(81, 4) if upper else F(20)
    mu = F(9, 2) if upper else F(13, 3)
    atoms = ([F(1, 2)] * 3, [F(3, 2)]) if upper else ([F(1)], [F(1)])
    data[s.ids["four", "sum", "Q"]] = Q / 32
    data[s.ids["four", "principal", "mu", 1]] = mu / 10
    for key, i in s.ids.items():
        if key[:3] == ("four", "frame", "u"):
            sign, k = key[-2:]
            data[i] = sum(v**k for v in atoms[sign]) / (18 * 2**k)
    for row in s.pos:
        assert sum(data[i] * c for i, c in row.items()) >= 0


if __name__ == "__main__":
    inequalities()
    audit(True)
    audit(False)
    endpoint(False)
    endpoint(True)
    print("Paired angle and moment bounds verified in both models")
