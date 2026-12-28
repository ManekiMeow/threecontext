"""Arithmetic for TT_CENTERED_SPLIT.md. No sign matrices are enumerated."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import isqrt, prod

TARGET = 277**2
TABLE = {3: [3072, 3520, 3840, 4032, 4096], 4: [1408, 1600, 1728, 1792]}


def b(j):
    return (8 + 2 * j) * 8 ** (j - 1) if j else 1


def blocks(r, largest):
    values = TABLE[r]
    assert values == [F(b(m) * b(11 - r - m), 4 ** (10 - r)) for m in range((11 - r) // 2 + 1)]
    for m, value in enumerate(values):
        n = 11 - r - m
        if n > 6:
            assert value * largest < TARGET
    assert max(values) * largest == 86016
    assert F(84, 100) * 86016 < TARGET
    for j in range(2, 7):
        assert 64 * b(j - 2) <= F(4, 5) * b(j)


def loss(r, T, norm_squared, spectral):
    trace = norm_squared / (20 * F(spectral))
    assert 0 < trace < r - 1
    assert max(TABLE[r]) * T * (1 - trace / (r - 1)) ** (r - 1) < TARGET


def three():
    cases = {}
    counts = {}
    for a, b0, c in combinations_with_replacement(range(9), 3):
        if a + b0 + c > 8:
            continue
        T = a * b0 + a * c + b0 * c
        assert T <= 21
        if max(TABLE[3]) * T >= TARGET:
            counts[T] = counts.get(T, 0) + 1
            cases[T] = (a, b0, c)
    assert counts == {19: 1, 20: 1, 21: 1}
    assert cases == {19: (1, 3, 4), 20: (2, 2, 4), 21: (2, 3, 3)}
    blocks(3, 21)
    # For 21 use the even count in the last position.
    loss(3, 19, 16, 11)
    loss(3, 21, 16, 7)
    assert F(8, 10) == F(4, 5) < F(4 * 6, 20)
    assert 20 * 4096 * F(92, 100) < TARGET

    # Negative triangle and its extension by one link.
    def cost(s):
        return 1 + F(s * s, 36)

    assert {864 * (10 - cost(s)) for s in (2, 6)} == {7680, 6912}
    assert 10 - cost(2) == F(80, 9)
    choices = {2: [b(2)], 3: [b(3), 864], 4: [b(4), 7680, 6912], 5: [b(5)], 6: [b(6)]}
    for j in (5, 6):
        assert 20 * 864 * F(80, 9) ** (j - 3) * b(8 - j) / 128**2 < TARGET
    remaining = set()
    for m in (2, 3, 4):
        for x, y in product(choices[m], choices[8 - m]):
            d = F(20 * x * y, 128**2)
            if d >= TARGET:
                assert d.denominator == 1 and isqrt(d.numerator) ** 2 != d.numerator
                remaining.add(d)
    assert remaining == {76800, 77760, 80640, 81920}


def four():
    # The sixteen rows of length four map to the stated vectors.
    for a, b0, c, d in product((0, 1), repeat=4):
        v = (a - d, b0 - d, c - d)
        z = sorted(abs(F(sum(v), 2) - x) for x in v)
        if sum((a, b0, c, d)) in (0, 4):
            assert z == [0, 0, 0]
        elif sum((a, b0, c, d)) == 2:
            assert z == [0, 0, 1]
        else:
            assert z == [F(1, 2)] * 3
    assert 4 * F(13, 6) ** 3 * max(TABLE[4]) < TARGET
    cases = {}
    for s in (0, 1):
        for v in combinations_with_replacement(range(8), 3):
            if sum(v) + s != 7:
                continue
            T = 4 * prod(v) + s * (v[0] * v[1] + v[0] * v[2] + v[1] * v[2])
            assert T <= 48
            if max(TABLE[4]) * T >= TARGET:
                cases[s, v] = T
    assert cases == {(0, (2, 2, 3)): 48, (1, (2, 2, 2)): 44}
    blocks(4, 48)
    loss(4, 48, 7, 3)
    loss(4, 44, F(21, 4), F(11, 4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    assert b(5) ** 2 == (144 * 512) ** 2
    three()
    four()
    print("Three-column and four-column split bounds passed.")
