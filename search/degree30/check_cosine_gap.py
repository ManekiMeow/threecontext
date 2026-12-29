"""Exact scalar comparisons in note 123. No solver or external modules."""

from fractions import Fraction as F


def check():
    # Weight count.
    a, b = F(".0018"), F(".0045")
    assert 8 * 9 + 132 + 1 / (1 - F(8, 9) - F(1, 132)) < 225
    assert F("11.5") ** 2 >= 132
    assert F(".38") < F(".62") ** 2
    assert F(".38") > F(1, 3) + F("11.5") * a + 9 * F(".62") * b
    assert 9 * b < 2 * F(".61") and F(".61") ** 2 < F(".38")
    assert F(".62") ** 2 / 6 > F(4, 63) == F(6, 9) ** 2 / 7
    assert 9 * (F(8, 63) - 5 * a - 132 * a**2) > F("1.05")

    # Principal planes and traces.
    l = F(1, 100000)
    w = F(".00317")
    h = F(1, 2)
    lo, hi = F(".4968"), F(".5032")
    s, c = F(".502"), F(".868")
    u, v = F("2.01"), F("1.17")
    assert l < w**2 and lo < h - w < h + w < hi
    assert s**2 > (1 - lo) / 2 and c**2 > (1 + hi) / 2
    q = F(".12499")
    assert q <= (h**2 - l) / 2
    assert u**2 * 2 * q >= 1 and v**2 * lo * (1 + lo) >= 1
    assert u**2 <= F("4.05")
    assert 2 * (1 + l) * (1 + F("4.05") * l) - 1 <= 1 + 11 * l

    # A-event and B-neighbour mass.
    assert hi * (1 + hi) / 2 <= F(".379")
    assert (1 + l) / 2 <= F(".501")
    assert q * F("2.85") ** 2 >= 1 + 132 * l * (F(".379") * v**2 + F(".501"))
    assert hi * (hi + h) * (1 + hi) / 2 <= F(".38")
    assert 2 * hi**2 * c * s <= F(".222")
    assert l + (1 + l) / 4 < F(".251")
    left = (
        F(".125") * F("2.85") * w
        + F(".38") * F("11.5") * (v * w) ** 2
        + F(".222") * F("2.85") * v * w
        + F(".251") * F("11.5") * 2 * l
    )
    assert 4 * left <= 9 * a

    # B-event and A-neighbour mass.
    y, z, j, k = map(F, (".253", ".438", ".872", ".501"))
    assert hi * s <= y and hi * c <= z and (hi + h) * c <= j and h + l <= k
    assert (s * w) ** 2 + j**2 < F(".88") ** 2 and k < F(".88")
    assert s * w + v * w * j + k <= F(".51")
    assert u * y + v * z <= F("1.03")
    r = F("3.1")
    assert q * r**2 > 1 + F("1.03") * w * F("11.5") * r + 132 * l
    right = (
        y * r * (s + u * F(".88")) * w
        + z * r * v * F(".51") * w
        + F(".51") * F("11.5") * l
    )
    assert 4 * right <= 9 * b

    # Frobenius estimate and upper endpoint.
    g = F("2.03")
    assert s * u + c * v <= g
    assert 16 * (((1 + s) * g + h) ** 2 + 2 * g**2) <= 19**2
    assert F(".949") ** 2 >= F(".9")
    assert ((1 + 11 * l) * F(".949") + 19 * w) ** 2 < F("1.05")
    assert F(1, 1250) < F(".03") ** 2
    # (k+1/2)^2 - (9/4)k = (k-1)(k-1/4).
    assert F(".47") >= F(1, 4)
    assert F(5, 2) / 1250 == F(2, 1000)

    # Two distinct pairs and the transfer product.
    assert (1 - F(".98") ** 2) ** 2 > F(1, 900)
    assert F(".02") < F(1, 4) ** 2
    cuts = [F(1, 1250), F(".001"), F(".002"), F(".02")]
    for i, nu in enumerate(map(F, [".539", ".571", ".724"])):
        assert (nu - h) ** 2 > F(5, 2) * cuts[i + 1] - F(1, 1000)
        assert (1 - (1 - cuts[i]) ** 2) * (1 - nu**2) > F(1, 900)
    assert 132 * 30 == 3960
    assert 9 * 132 < 35**2 and 9 * 800 < 85**2
    for r, b in enumerate(map(F, ["1.415", "1.733", "2", "2.237"]), start=2):
        assert b**2 >= r and r * (b + F(2 * (10 - r), 23)) ** 2 < 9 * (r - 1)


if __name__ == "__main__":
    check()
    print("Both principal cosine gaps: scalar estimates verified")
