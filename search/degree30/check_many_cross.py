"""Two scalar inequalities for the count of pairs with two nonzero transfers."""

from fractions import Fraction as F


def check(single=False):
    theta, gamma, alpha, beta, eta, L = map(F, ("4.325", "0.75", "2.35", "7.36", "1.13", "7.3"))
    assert theta + gamma / 2 == 2 * alpha
    margin = 30 * L - 3 * beta - F(89, 2) * alpha - 92
    assert margin == F(69, 200)
    rows = (
        (
            0,
            F(3, 20),
            [0, 25, 42, 76, 125, 175, 200, 125, 0, 0],
            [10, 60, 100, 100, 100, 100, 100, 100, 0, 0],
        ),
        (F(3, 20), 1, [0] * 10, [0, 25, 50, 0, 0, 0, 0, 0, 0, 0]),
    )
    if single:
        theta, gamma, alpha, beta, eta, L = map(F, ("4.34", ".545", "0", "7.13", "1.143", "7.11"))
        margin = 10 * L - beta - 8 * F("1.132") * (theta + gamma / 2) - 22
        assert margin == F(249, 1250)
        rows = (
            (
                0,
                F(3, 20),
                [15, 37, 55, 104, 153, 194, 156, 73, 0, 0],
                [38, 100, 100, 100, 100, 100, 100, 40, 0, 0],
            ),
            (F(3, 20), 1, [0] * 10, [0, 35, 44, 0, 0, 0, 0, 0, 0, 0]),
        )
    for lower, upper, aa, ll in rows:
        for c in range(10):
            a = F(aa[c], 100)
            lam = F(ll[c], 100)
            assert a >= 0 and 0 <= lam <= 1
            b = theta + gamma * lam
            v = b + 2 * a
            for d in (lower, upper):

                def polynomial(z):
                    den = 9 * (b + v) - b * z
                    gain = 2 * b * z * (v + alpha / 24) ** 2 / v
                    val = (
                        c
                        - L
                        + (beta - 4 * a - 5 * gamma * lam) * d
                        - alpha**2 * (8 + d) / (288 * v)
                        + eta * (1 - d) * (8 - c + (1 + c) * d - z)
                    )
                    return den * val + (1 - d) * gain

                # Positive quadratic on [p,q] by endpoints and stationary point.
                p, q = 8 - c, 9 - c
                A = (polynomial(1) + polynomial(-1)) / 2 - polynomial(0)
                B = (polynomial(1) - polynomial(-1)) / 2
                assert polynomial(p) > 0 and polynomial(q) > 0
                if A > 0 and p < -B / (2 * A) < q:
                    assert 4 * A * polynomial(0) > B**2
    print("40 quadratic inequalities verified. Margin", margin)


if __name__ == "__main__":
    check()
    check(single=True)
