"""Rational scalar checks for the two rigid events argument. No search."""

from fractions import Fraction as F


def project(gram, v):
    """Compute v^T G^{-1} v by a rational Schur complement."""
    out = F(0)
    while gram:
        pivot = gram[0][0]
        assert pivot > 0
        out += v[0] ** 2 / pivot
        v = [x - y * v[0] / pivot for x, y in zip(v[1:], gram[0][1:])]
        gram = [
            [x - row[0] * y / pivot for x, y in zip(row[1:], gram[0][1:])]
            for row in gram[1:]
        ]
    return out


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    q = F(1, 12)
    # A neighbor sum r >= 2/9 is impossible if all four positions are hit.
    r = F(2, 9)
    assert 2 + 1 / (9 * r) + F(12, 5) + 1 / (F(13, 36) - r) == F(121, 10)
    # For one or two remaining neighbors.
    assert 4 + F(7, 6) + q + 4 * q - 4 * q == F(21, 4)
    assert 4 * 8 * F(7, 36) > F(21, 4)
    r = F(1, 9)
    assert (8 * r + F(7, 36)) ** 2 / r == F(169, 16) > F(21, 2)

    # Two events seeing only half the mass.
    def square(k, mu):
        return (
            4 * (1 + k) * (1 + (4 * mu - 2) * k + k**2) / ((1 + 2 * k) * (3 - k) ** 2)
        )

    a = square(F(1, 14), F(1, 2))
    assert a == F(2955, 6724) < F(663, 1000) ** 2
    assert F(1, 9) + (F(663, 1000) - F(1, 3)) ** 2 < F(11, 50)
    assert square(F(-5, 17), 1) == F(108, 343)
    lower = F(5, 12) - F(11, 50)
    assert lower == F(59, 300)
    # The two projection arguments for |I| = 2.
    gram = [[F(1), F(2, 3), q], [F(2, 3), F(2), 2 * q], [q, 2 * q, q]]
    col = [q, F(0), F(0)]
    extra = [row + [x] for row, x in zip(gram, col)] + [col + [q]]

    def first(t):
        return 12 * (19 * t * t - 14 * q * t + 28 * q * q) / 23 - 2 * t

    def second(t):
        return (2664 * t * t - 648 * t + 25) / 246

    # Quadratic identities, so three evaluations suffice.
    for t in map(F, range(3)):
        v = [3 * t, 2 * t, q]
        assert project(gram, v) - 2 * t == first(t)
        assert project(extra, v + [F(0)]) - 2 * t == second(t)
    upper = F(35, 162)
    assert first(upper) == F(28, 50301) > 0
    assert 12 * (38 * upper - 14 * q) / 23 > 2
    assert F(5, 12) - (1 - F(7, 36)) / 9 - F(1, 9) == upper
    assert second(lower) > 0 and 5328 * lower > 648
    print("Both Gram polynomials and all scalar comparisons verified.")


if __name__ == "__main__":
    check()
