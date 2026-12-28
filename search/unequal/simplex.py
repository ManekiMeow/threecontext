"""Check both specializations of the simplex norm bound over the rationals."""

from fractions import Fraction as F


def coeffs(k, x, y, L):
    d = k - 1
    G = []
    for t, z in ((x, y), (d * d / x, d * y / x)):
        g = 2 * (1 + z) / (1 + t)
        G.append(g)

        def P(h):
            u = F(k - h, h * d)
            b = g / (1 + z * u)
            return 2 * b - b * b * (1 + t * u)

        yield [P(h) for h in range(1, k + 1)]
    yield [2 * L * (sum(G) - 1) - (1 + y * y / x) * L * L, (1 + L) ** 2 - 2 * L * G[1]]


def verify(k, x, y, L, d, expected):
    actual = [[d * t for t in a] for a in coeffs(k, x, y, L)]
    if actual != expected:
        raise ValueError(actual)
    print("verified simplex coefficients", k)


if __name__ == "__main__":
    verify(2, F(8, 39), F(12, 65), F(130, 47), 55225, [[0, 3696], [0, 48336], [0, 585625]])
    verify(3, F(1), F(1), F(5, 4), 16, [[0, 0, 0], [0, F(128, 25), F(384, 25)], [38, 33]])
    if not F(55225, 585625) == F(2209, 23425) < F(5, 53):
        raise ValueError("cap")
