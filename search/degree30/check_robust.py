"""Small rational checks for Theorem 3.48bh."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

from fractions import Fraction as F

assert F(707, 1000)**2 < F(1, 2)
assert F(707, 1000) * (F(707, 1000) + F(6, 25))**2 >= F(5, 8)
assert (F(19, 25)**2 - F(9, 16))**2 > F(16, 216000)
assert (1 + F(707, 1000))**2 * F(11, 32) >= 1
assert F(708, 1000)**2 > F(1, 2)
assert (2 - F(708, 1000))**2 * F(3, 5) >= 1
for k in [2, 3]:
    for z in [F(0), F(1, 2)]:
        v = F(k * (k**2 - 1), 12 * 8**2)
        val = (
            F(11, 32) * (1 - z)**2 / k
            + F(8, 5) * v + F(3, 5) * z**2
            + F(3, 8) * ((1-z)**2 / k + v + z**2)
        )
        print(k, z, val, float(val))
        assert val <= F(1919, 5120) < F(3, 8)
assert 4 / (F(1, 64)**2 - F(1, 72000)) + 18 + 2 < 18000
