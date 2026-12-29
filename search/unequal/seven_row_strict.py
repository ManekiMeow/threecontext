"""Rational comparisons for SEVEN_ROW_STRICT.md."""

from fractions import Fraction as Q


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    a, b, H = Q(".958"), Q("1.223"), Q("6.970")
    assert (H - b) ** 2 > 6 * (7 - b * b)
    assert (
        7 * a
        + 7 * (1 - a * a) / (2 * a)
        - (24 * Q(1, 81) + 7 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
        < H
    )
    print("Variance threshold checked")

    low = {
        8: Q("2.828427"),
        10: Q("3.162277"),
        11: Q("3.316624"),
        12: Q("3.464101"),
        13: Q("3.605551"),
    }
    high = {i: x + Q(".000001") for i, x in low.items()}
    for i, x in low.items():
        assert x * x < i < high[i] ** 2
    assert (5 * high[8] + high[10] + high[13]) / 3 < H
    assert (5 * high[8] + high[11] + high[12]) / 3 < Q("6.97429")
    assert 162 * (Q("6.97429") - H) < Q(".70")
    assert 3 / high[12] > Q(".86")
    for k in (3, 4):
        assert 36 * Q(3, k) * (1 / high[8] - 1 / low[8 + k]) > Q("1.75")
        assert low[11] + low[12] - high[8 + k] / k * (7 - H) > Q("6.747")
    print("Block estimates checked")

    assert Q(".70") == Q(".4") * Q("1.75")
    assert Q("1.57") < low[8] * (H - 5) - 4
    assert high[8] * 2 < 8 - Q("1.57")
    assert low[11] - high[12] * (7 - H) > 2
    assert high[12] + 2 < 6
    for A, B, C in [
        (Q(".86") * Q(2, 3), Q("1.57"), 1),
        (Q(".86") * Q(12, 7), Q(".747"), Q(2, 3)),
    ]:
        # A(B-Cz)^2 + 1.75 z - .70 has negative discriminant.
        assert (Q("1.75") - 2 * A * B * C) ** 2 < 4 * A * C * C * (A * B * B - Q(".70"))
    assert 3 - (H - 6) ** 2 == Q("2.0591") > Q(9, 25) + Q(90, 53)
    print("Both strict quadratics and the omitted mass checked")


if __name__ == "__main__":
    main()
