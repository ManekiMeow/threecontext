"""Rational arithmetic for the weighted deficit proof, after the endpoint identities."""

from fractions import Fraction as Q


def check():
    def F(x):
        return 162 * x / (64 - 37 * x)

    def g(e):
        return 64 * e / (27 + 37 * e)

    def b(e):
        return 27 * e / (4 + 5 * e)

    assert (2 * Q(9, 4) + 1) ** 2 > 30
    e = Q(1, 10)
    assert g(e) > 2 * e
    assert 4 / (3 + e) > Q(5, 4)
    assert 9 * Q(5, 3) / (4 - Q(1, 6)) < 4
    assert (1 - 5 * e / 3) / (1 - e) == Q(25, 27)
    assert (75 * Q(5, 3) - 65 * Q(5, 4)) / 2 == Q(175, 8)
    assert Q(175, 8) * e < Q(9, 4)
    assert Q(5, 16) ** 2 + (Q(9, 4) - 8) / 192 == Q(13, 192)
    assert Q(25, 27) * Q(4, 9) > 6 * Q(13, 192)

    # In y coordinates conjugate 2x2 matrices by diag(1,sqrt(5)).
    def mul(A, B):
        return tuple(
            sum(A[2 * i + k] * B[2 * k + j] for k in range(2))
            for i in range(2)
            for j in range(2)
        )

    D = (0, Q(-5, 4), Q(-1, 4), Q(1, 2))
    Wi = (1, 0, 0, Q(5, 9))
    assert tuple(144 * x for x in mul(mul(D, Wi), D)) == (25, -50, -10, 65)

    # Equivalently, in Note 111 coordinates conjugated by diag(1,sqrt(15)).
    D = (0, Q(-15, 16), Q(-1, 16), Q(1, 8))
    Wi = (Q(4, 3), 0, 0, Q(20, 9))
    assert tuple(144 * x for x in mul(mul(D, Wi), D)) == (
        Q(75, 4),
        Q(-75, 2),
        Q(-5, 2),
        Q(65, 4),
    )

    e = Q(6, 5) / (10 * Q(5, 3))
    assert e == Q(9, 125) < Q(1, 13)
    assert 108 / (4 + 5 * e) ** 2 > 3
    assert b(e) - 2 * e < Q(31, 100) and F(Q(31, 100)) < 1
    assert b(e) - 3 * e < Q(1, 4) and F(Q(1, 4)) < Q(3, 4)
    assert 3 * (b(e) - 2 * e) < 1 - e
    assert F(Q(1, 2)) == Q(162, 91) < 2 - 2 * e
    for x in (Q(0), Q(1, 20), Q(1, 10)):
        assert F(g(x)) == 6 * x
        assert (3 * g(x) - b(x)) * (27 + 37 * x) * (4 + 5 * x) == 39 * x * (1 - x)
        lam = 2 * (2 * (1 - x) / 5 - Q(1, 3) - 5 * x / 12)
        assert 30 * lam == 4 - 49 * x
        assert (
            9 * (2 * (1 - x) - (Q(6, 5) - 40 * x / 3) * (1 + 64 * x - 20 * lam))
            == 11600 * x * x - 1262 * x + 36
        )
        assert (
            15 * (3 * (1 - x) + (35 * x / 3 - Q(6, 5)) * (1 + 64 * x))
            == 11200 * x * x - 1022 * x + 27
        )
    assert 1262**2 < 4 * 11600 * 36 and 1022**2 < 4 * 11200 * 27


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
    print("Weighted deficit identities and scalar inequalities verified")
