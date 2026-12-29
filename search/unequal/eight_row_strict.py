"""Small rational inequalities for EIGHT_ROW_STRICT.md. No certificate file."""

from fractions import Fraction as Q


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    a, b, H = Q(".956"), Q("1.264"), Q("7.959")
    assert (H - b) ** 2 > 7 * (8 - b * b)
    assert (
        8 * a
        + 8 * (1 - a * a) / (2 * a)
        - (33 * Q(1, 81) + 8 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
        < H
    )
    print("Variance threshold checked")

    low = {
        8: Q("2.828427"),
        10: Q("3.162277"),
        11: Q("3.316624"),
        12: Q("3.464101"),
        13: Q("3.605551"),
        14: Q("3.741657"),
    }
    high = {i: x + Q(".000001") for i, x in low.items()}
    for i, x in low.items():
        assert x * x < i < high[i] ** 2
    assert (6 * high[8] + high[10] + high[14]) / 3 < H
    assert (6 * high[8] + 2 * high[12]) / 3 < Q("7.96626")
    assert 162 * (Q("7.96626") - H) < Q("1.18")
    assert 3 / high[13] > Q(".83")
    for k in (3, 4, 5):
        assert 36 * Q(3, k) * (1 / high[8] - 1 / low[8 + k]) > Q("1.64")
        assert low[8 + k] + low[16 - k] > Q("6.922")
        assert high[8 + k] / k * (8 - H) < Q(".046")
    print("Block estimates checked")

    assert Q("1.18") < Q(".72") * Q("1.64")
    assert Q("1.54") < low[8] * (H - 6) - 4
    assert high[8] * 2 < 8 - Q("1.54")
    assert Q("1.18") < Q(".83") * Q("1.2") ** 2
    assert low[11] - high[13] * (8 - H) > Q("2.2")
    assert high[13] + Q("2.2") < 6
    for A, B, C in [
        (Q(".83") * Q(2, 3), Q("1.54"), 1),
        (Q(".83") * Q(15, 8), Q(".876"), Q(2, 3)),
    ]:
        # A(B-Cz)^2 + 1.64 z - 1.18 has negative discriminant.
        assert (Q("1.64") - 2 * A * B * C) ** 2 < 4 * A * C * C * (A * B * B - Q("1.18"))
    assert 2 - (H - 7) ** 2 == Q("1.080319") > Q(27, 25)
    print("Both strict quadratics and the omitted mass checked")


if __name__ == "__main__":
    main()
