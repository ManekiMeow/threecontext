"""Reproduce the rational constants in the directed-overlap lower bound."""

from fractions import Fraction as F
from math import comb


def main():
    k2, t = F(1, 24), F(4, 375)
    assert k2 / 4 < t
    assert k2 < F(21, 100) ** 2
    assert t / (t + F(9, 56)) < F(1, 16)
    assert t < F(9, 784)
    assert F(121, 100) ** 2 * k2 / 4 < F(1, 64)
    for l, c, val, lim in [(4, F(3, 4), F(211, 66), F(16, 5)), (9, 1, F(65, 12), F(11, 2))]:
        vals = [
            F(5 * d, 12) + F(l + min(l - d, comb(d, 2)) + c * d, d + c)
            for d in range(1, min(l, 8) + 1)
        ]
        assert max(vals) == val < lim
    h = F(3, 5)
    a = F(1, 36) + F(8, 5) ** 2 / 32
    b = 3 * h * h / 162 - F(2, 15)
    c = F(1, 18) - 2 * h**3 / 162
    assert c - b * b / (4 * a) == F(6841, 436500) > F(1, 64)
    assert 4 * t + 280 * t * t / F(23, 16) ** 2 < F(3, 50)
    assert (F(1, 3) - F(3, 50)) ** 2 / (1 + F(11, 6) ** 2) > F(1, 64)
    print("All scalar bounds and the two degree estimates verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
