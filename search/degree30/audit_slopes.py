"""Rational scalar checks for the slope bounds. Run with assertions enabled."""

from fractions import Fraction as Q

from audit_angle_all import convert


def minimum(func):
    grid = [[func(Q(i, 6), Q(j, 5)) for j in range(6)] for i in range(7)]
    return min(
        (
            sum(
                a * b * grid[u][v]
                for u, a in enumerate(convert(6, i))
                for v, b in enumerate(convert(5, k))
            ),
            i,
            k,
        )
        for i in range(7)
        for k in range(6)
    )


def data(k, z, d):
    a, b = Q(1, 8), (11 - k) / 216
    if k == 2:
        w, eta = 7 * (z + 3) / 144, Q(0)
    else:
        w, eta = Q(2, 15) + Q(4, 45) * (-z if k == 22 else z), Q(7, 144)
    f = (w - a - 3 * b * z) * d * d + (2 * w + eta - a - b * z) * z * z
    g = (
        1
        + 20 * b * z
        + a * (d * d + 5 * z * z)
        + b * (5 * d * d * z + 7 * z**3)
        - (Q(9, 2) - z * z) * w
        - 3 * eta / 4
    )
    return f, g


def check_polynomials():
    # Degree <=3 in each input. A four-point grid therefore suffices.
    for z in map(Q, range(4)):
        for d in map(Q, range(4)):
            f, g = data(Q(2), z, d)
            assert 144 * f == (3 - 11 * z) * d * d + 8 * (3 + z) * z * z
            assert 288 * g == 98 * z**3 + 222 * z * z + 177 * z + 99 + (60 * z + 36) * d * d
            f, g = data(Q(22), -z, d)
            assert 2160 * f == (18 - 138 * z) * d * d + 137 * (3 + 2 * z) * z * z
            assert (
                8640 * g == 3848 * z**3 + 6552 * z * z + 5344 * z + 3141 + (2200 * z + 1080) * d * d
            )
            f, g = data(Q(-1, 8), z, d)
            assert 8640 * f == (72 - 567 * z) * d * d + (1644 + 1091 * z) * z * z
            assert (
                8640 * g == 3883 * z**3 + 6552 * z * z + 5444 * z + 3141 + (2225 * z + 1080) * d * d
            )
        assert 192 * data(Q(2), z, Q(3, 2) - z)[0] == -4 * z**3 + 80 * z * z - 45 * z + 9
        assert 4320 * data(Q(22), -z, Q(3, 2) - z)[0] == 272 * z**3 + 1686 * z * z - 729 * z + 81
        assert (
            43200 * data(Q(22), -z, Q(11, 10) + z)[1]
            == 30240 * z**3 + 62360 * z * z + 51910 * z + 22239
        )
        assert (
            54000 * data(Q(-1, 8), z, Q(6, 5) - z)[0]
            == 3275 * z**3 + 19230 * z * z - 6183 * z + 648
        )
        assert (
            34560 * data(Q(-1, 8), z, Q(3, 2) + z)[1]
            == 24432 * z**3 + 57228 * z * z + 54761 * z + 22284
        )
    assert 45**2 < 4 * 74 * 9
    assert 729**2 < 4 * 1686 * 81
    assert 6183**2 < 4 * 19230 * 648
    for a, b, c in [
        (98, 222, 177),
        (3848, 6552, 5344),
        (30240, 62360, 51910),
        (3883, 6552, 5444),
        (24432, 57228, 54761),
    ]:
        assert b * b < 3 * a * c
    assert 46 - 24 * Q(2, 5) ** 2 > 36
    assert data(Q(22), Q(11, 10), 0)[1] == Q(239, 30000)
    assert data(Q(-1, 8), Q(-1), Q(1, 2))[1] == Q(319, 34560) > Q(1, 128)
    assert data(Q(-1, 8), Q(-3, 2), 0)[1] > -1 + Q(1, 128)


def pair(u, v):
    x = 1 + 2 * u
    t = -x + (x + Q(6, 5)) * v
    z, d = (t - x) / 2, (t + x) / 2
    return x * x * (1 - x * x) ** 2 + 16 * (3 + x) * (x + t) ** 2 * (data(Q(2), z, d)[1] - Q(1, 8))


def M(x):
    return (89 * x**6 + 51 * x**5 - 25 * x**4 + 357 * x**3 + 1160 * x * x + 3264 * x + 9792) / 576


def marked(j, x, t):
    z, d = (t - x) / 2, (t + x) / 2
    h = Q(4, 45) * (x - Q(3, 2))
    r = data(Q(-1, 8), z, d)[1] - Q(1, 128)
    return M(x) - (x + 3) * (24 * h + ((3 + x * x / 6) * h - j * r) * (x + t) ** 2)


def main():
    check_polynomials()
    for x in map(Q, range(8)):
        alpha = Q(1, 8) - Q(89, 1728) * x
        assert M(x) * (3 - x) == 3 * (17 + alpha * x * x * (x * x - 1) ** 2)
    for k in [0, 1]:
        least = minimum(lambda u, v, k=k: pair(u, (v + k) / 2))
        assert least[0] >= 0
        print("slope 2, interval", k, least)
    for j, l, r in ((0, -3, Q(6, 5)), (1, -3, Q(-3, 2)), (2, Q(-3, 2), Q(6, 5))):
        least = minimum(lambda u, v, j=j, l=l, r=r: marked(j, Q(3, 2) * (1 + u), l + (r - l) * v))
        assert least[0] > 0
        print("slope -1/8, interval", j, least)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
