"""Scalar bounds and exact assembly check for the paired moment lines."""

from fractions import Fraction as F

import angle_line
from model import System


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
    assert F(".15") + F(3, 2) * F(".81") <= F(7, 5)
    assert F(27, 32) == F(1, 4) * F(3, 2) ** 3
    assert F(27, 32) > F(1, 10) * 2**3
    # Lines on each sign, including the switch at 1/5.
    for z in [F(-1, 10), F(0), F(1, 5), F(1, 4)]:
        d = 2 + 4 * z
        fourth = (d**2 + 144 * z**2 / d) / 2
        sixth = d**3 / 4 + 108 * z**2
        H = max(z, -5 * z / 2)
        assert fourth <= 2 + 4 * H + 12 * z
        if z <= F(1, 5):
            assert sixth <= 2 + 12 * H + 28 * z
            rad = d**3 / 2 + 72 * z**2
            if z <= 0:
                assert rad <= 4
                assert (1 + 6 * z) ** 7 <= (1 + 8 * z) ** 3
            else:
                assert rad <= F("3.73") ** 2
                assert ((F("3.73") + 12 * z) / 2) ** 7 <= (1 + 65 * z) ** 3
        if z >= F(1, 5):
            c = 3 * d / 4
            bound = F("3.05") if z == F(1, 5) else F("3.375")
            assert (12 * z) ** 2 <= c**3 <= bound**2
            assert c**3 + (bound - 12 * z) ** 2 <= 2 + 40 * z
            assert c**7 <= (1 + 65 * z) ** 2
        assert 1 + (8 if z < 0 else 65) * z <= 1 + 17 * H + 48 * z

    for z in [F(-1, 10), F(1, 2)]:
        H = F(7, 5) * lim
        d = 2 + 4 * z
        a = F(3, 2)
        assert H >= max(z, -5 * z / 2)
        assert a**2 * d <= 2 + 4 * H + 12 * z
        assert a**4 * d <= 2 + 12 * H + 28 * z
        assert a**5 * d <= 1 + 17 * H + 48 * z
    # Linear conversion from unmarked to corrected moments.
    assert 18 - 4 * F(7, 5) == F(62, 5)
    assert 9 * (27 - F(7, 3)) - 12 * F(7, 5) == F(1026, 5)


def audit(dim):
    # Compare each integer form coefficient by coefficient against the
    # formulas using all scalar moment coordinates as independent inputs.
    s = System()
    angle_line.apply(s, dim=dim)
    assert len(s.pos) == 5
    for target in range(len(s.ids)):

        def val(key):
            return F(s.ids[key] == target)

        def moment(side, j):
            return 18 * 2**j * val(("four", "frame", "u", side, j))

        unit = val(("moment", (), (), ()))
        Q = 32 * val(("four", "sum", "Q"))
        mu1 = 10 * val(("four", "principal", "mu", 1))
        q = Q / 6 - unit - mu1 + 9 * unit / 4
        e = F(0) if dim else 54 * val(("four", "frame", "u", 2, 1))
        H = unit / 4 - q + 7 * e / 5
        z = (moment(1, 3) - moment(0, 3)) / 12
        lines = [
            H - z,
            2 * H + 5 * z,
            2 * unit + 4 * H + 12 * z - moment(1, 4) - moment(0, 4),
            2 * unit + 12 * H + 28 * z - moment(1, 6) - moment(0, 6),
            unit + 17 * H + 48 * z - moment(1, 7),
        ]
        for row, expected in zip(s.pos, lines):
            assert row.get(target, 0) == 60 * expected


if __name__ == "__main__":
    inequalities()
    audit(True)
    audit(False)
    print("Paired angle and moment bounds verified in both models")
