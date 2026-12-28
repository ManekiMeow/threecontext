"""Small rational checks for SPECTRUM.md, using cubic interpolation."""

from fractions import Fraction as R


def f(x):
    return x * x * (3 - x)


def g(x):
    return x * x * (3 + x)


def H(x, b):
    return f(x) + b * (3 - b) ** 2 + 4 * g((x + 1 - b) / 4)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    a = R(11, 10)
    half = R(1, 2)
    assert g(a) + 3 * f(a / 3) - 6 == R(26, 1125)
    assert 2 * a - a**2 / 3 < 2
    assert min(f(R(2)), f(1 + a)) + g(a) > 8
    for x in (1 + a, R(3)):
        assert x * x >= 6 * (x - 1 - a) + 3 * (x - 1 - a) ** 2
    # Cubic identities at four distinct values, with rational arithmetic.
    for x in map(R, range(4)):
        z = x - 1
        assert 8 - f(x) - 2 * g(z / 2) == 3 * (3 - x) ** 2 * (x + 1) / 4
        assert x * x * (x - 2) - (z * z + z**3 / 4) == 3 - (3 - x) * (3 * x * x + 5) / 4
        assert f(x) + g(a) + g(x - 1 - a) - 8 == 3 * (x + 1) * (31 - 10 * x) / 100
        assert f(1 + x) == 2 + 3 * x - x**3
        assert x * (3 - x) ** 2 + g(1 - x) == 4
        assert f(x) + 3 * g(x / 3) == 4 * x * x - 8 * x**3 / 9
        assert x * x - (6 * z / 2 + 3 * z * z / 4) == (3 - x) ** 2 / 4
        assert H(x, 3 - x) == 2 * f(x) + 4 * g(z / 2)
        assert 4 * (4 - x) + R(3, 4) * x * x == R(32, 3) + R(3, 4) * (x - R(8, 3)) ** 2
    for x in (R(2), R(3)):
        assert H(x, 0) > 10 and H(x, 3 - x) > 10
    assert H(R(8, 5), half) > 10 and H(R(8, 5), R(2, 3)) > 10
    assert H(R(3, 2), half) == 10 and g(R(3, 2)) > 10
    assert 8 + 6 * g(R(1, 3)) > 10
    # Q and triple-trace witnesses. D includes padding.
    for n, d, entries in [
        (31, 19, [-3, 1, 1]),
        (32, 20, [-3, -1, 1, 1]),
        (32, 19, [-3 * half, half, half, half, 1]),
    ]:
        assert sum(entries) == 2 * (n - 3) - 3 * d
        assert sum(g(t) for t in entries) == 2 * (n - 27)
        q = (sum(R(t) ** 2 for t in entries) + 8 * n - 9 * d) / 4
        assert q == (22 if d == 20 or n == 31 else R(89, 4))
    # The last example uses lambda^2=3lambda-1.
    # Check feasibility by 2 <= (1+lambda)(2-lambda)=3-2lambda,
    # true since 0<lambda<1/2. For the 2-by-2 block after removing
    # 2I the roots are 1-2lambda and lambda-1.
    for x in map(R, range(4)):
        assert (1 - 2 * x) + (x - 1) == -x
        assert (1 - 2 * x) * (x - 1) * (2 - x) + (1 + x) * (2 - x) - 2 == (2 * x - 2) * (
            x * x - 3 * x + 1
        )
    print("Cubic identities, scalar thresholds and all four spectral examples passed.")


if __name__ == "__main__":
    check()
