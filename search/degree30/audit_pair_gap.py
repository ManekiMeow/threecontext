"""Small rational inequalities in the uniform pair gap (note 107)."""

from fractions import Fraction as F


def sqrt_gap(a, b, t):
    """Check sqrt(a) - sqrt(b) > t exactly, for nonnegative inputs."""
    d = a - b - t * t
    assert min(a, b, t) >= 0 and d > 0 and d * d > 4 * b * t * t


def check():
    t = F(1, 1000)
    x, y = F(62, 100), F(38, 100)
    assert (1 + x) ** 2 / 132 > 9 * t and x * x / 9 > 9 * t
    assert 32 * t < F(18, 100) ** 2
    sqrt_gap(x / 3, y * y / 2, F(18, 100))
    assert 9 * (8 + 1 / x + 1 / y) < 111 and 111 * 9 * t < 1
    for b, z in [(F(3, 4), F(9, 32)), (F(81, 100), (F(81, 100) ** 2 - F(1, 4)) / 2)]:
        sqrt_gap((6 - 2 * b + z) / 9, z, F(19, 100))
    b = F(16, 50000)
    d = F(9, 100)
    r = F(66, 10000)
    assert 144 * b / 7 < r < min((s * (1 - s * s)) ** 2 for s in (d, 1 - d, 1 + d))
    assert 36 * r < F(49, 100) ** 2
    assert 18 * d * d * (3 + d) + 9 * b / 2 < 6 < 12 * (1 - d) ** 2
    z = -F(59, 100)
    for k in (0, (z + F(3, 2)) ** 2):
        assert 3848 * z**3 + 6552 * z**2 + 5344 * z + 3141 + (2200 * z + 1080) * k > 8640 * F(
            15, 100
        )
    assert (F(1, 8) - 11 * d / 216) * (1 - d * d) ** 2 > F(7, 60)
    c = 1 / (8 * (1 - 2 * d) ** 2 * F(15, 100))
    assert c > F(1, 4) and c * b < F(4, 10000)
    assert F(60, 7) + 2 * (1 + d) ** 2 * F(101, 100) * c < 12
    sqrt_gap(4 * t, 12 * b, 3 * b / 8)


if __name__ == "__main__":
    check()
    print("Pair gap and angle stability constants verified.")
