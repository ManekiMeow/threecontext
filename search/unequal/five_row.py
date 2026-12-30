"""Rational comparisons for FIVE_ROW.md. No certificate file."""

from fractions import Fraction as Q


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    a, b, H = Q(".96"), Q("1.16"), Q("4.9833")
    assert (H - 4) ** 2 > Q(20, 21) > Q(45, 53) > Q(9, 25)
    assert (H - b) ** 2 > 4 * (5 - b * b)
    assert (
        5 * a
        + 5 * (1 - a * a) / (2 * a)
        - (14 * Q(1, 81) + 5 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
        < H
    )
    print("Degree and variance thresholds checked")

    low = {
        8: Q("2.828427"),
        9: Q(3),
        10: Q("3.162277"),
        11: Q("3.316624"),
        12: Q("3.464101"),
    }
    high = {i: x + Q(".000001") for i, x in low.items()}
    for i, x in low.items():
        assert x * x <= i < high[i] ** 2
    assert (3 * high[8] + high[9] + high[12]) / 3 < H
    assert (3 * high[8] + high[10] + high[11]) / 3 < Q("4.9881")
    assert 162 * (Q("4.9881") - H) < Q(".78")
    assert 3 / high[11] > Q(".90")
    assert low[8] * (H - 3) > 4 + Q("1.60")
    assert high[8] * 2 < 8 - Q("1.60")
    x, y, z = Q(".45"), Q("1.60"), Q("1.85")
    assert (z - 4 * x * y) ** 2 < 16 * x * (x * y * y - Q(".78"))
    print("First trace and state comparisons checked")

    k = Q(1, 25)
    for r, s in [(2, 3), (3, 2)]:
        R, S = 8 + r, 8 + s
        delta = low[R] * low[S] - r * s * k**2
        upper = high[R] * high[S] - r * s * k**2
        assert delta > 0
        assert Q(108, r) * (1 / high[8] - 1 / low[R]) > z
        assert Q(108, r) * (1 / high[8] - high[S] / delta) > z
        assert Q("1.23") * upper < 54 * r * s * k < Q("1.24") * delta
        assert 27 * r * s * k**2 * (high[R] + high[S]) < Q(".161") * delta
        assert low[S] * (1 - (5 - H) / s) + k * (r - (5 - H)) > Q("3.25")
        assert high[S] / s < Q("1.59")
    assert Q("1.5") * Q("1.23") - Q(".161") - Q("1.24") ** 2 * Q("1.59") / 3 > Q(".78")
    assert 4 + (H - 4) ** 2 == Q("4.96687889") < 9 * (1 - Q(".271") - Q(".177"))
    print("Mixed comparison matrix, final contradiction and mass checked")


if __name__ == "__main__":
    main()
