"""Rational verification of the signed missing-partner test."""

from fractions import Fraction as Q


def coefficients(f, degree):
    # Newton forward interpolation at 0,...,degree.
    basis = [Q(1)]
    values = [f(t) for t in range(degree + 1)]
    out = [Q(0) for _ in values]
    for k in range(degree + 1):
        for j, b in enumerate(basis):
            out[j] += b * values[0]
        values = [b - a for a, b in zip(values, values[1:])]
        basis = [(a - k * b) / (k + 1) for a, b in zip([Q(0)] + basis, basis + [Q(0)])]
    return out


def check():
    a, d, offset = Q(".4"), Q("-.3"), Q("-.06")

    def slope(x):
        return 2 * x + x**2 - 2 * offset * x

    assert slope(a) > 0 and slope(d) == -Q(".546")
    assert 3 * a - slope(a) == 3 * d - 2 * slope(d) == Q(".192")
    assert (a - d) / 2 == Q(".35")
    assert a**2 == Q(".16") and d**2 - a**2 == -Q(".07")
    assert 9 * offset**2 == Q(".0324")
    e, h = Q(1, 2000), Q(".011")
    assert h**2 > e * (Q(2, 9) + h / 3) and 2 * h > e / 3
    c_max = 1 - offset**2 + Q(".546") * (Q(2, 3) + h)
    assert Q(".192") * (Q(2, 3) - h) - 6 * offset**2 - Q(9, 2) * c_max * h > Q(".03")
    for n, s, e, centers in [
        (3, 1, Q(1, 2000), (".0045", ".006")),
        (6, -1, Q(1, 2000), ("0", "0")),
        (6, -1, Q(1, 2500), ("-.0039", "-.00525")),
    ]:
        for (k, alpha), value in zip([(0, a), (Q(".546"), d)], centers):
            shift = Q(value)

            def f(t):
                w = t + shift
                nu = Q(2, 3) - w
                u = Q(9, 2) * (1 - offset**2 + k * nu)
                left = Q(".192") * nu - offset**2 * n - s * u * w
                right = nu * ((u + 3 * alpha) ** 2 + (3 * (a - d) / 2) ** 2)
                return left**2 * (Q(2, 9) + w + e / 9) - right * (e * (Q(2, 9) + w / 3) - w**2)

            c0, c1, c2, c3, c4, c5 = coefficients(f, 5)
            assert c0 > Q(".00002") and c2 > 25 and abs(c3) < 18 and c4 >= 0 and not c5
            assert (abs(c1) < Q(".004")) if shift else (c1 > 0)

    assert 25 - 18 * Q(".017") > 24
    assert Q(".004") ** 2 < 4 * Q(".00002") * 24


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
    print("All missing-partner discrepancy checks passed")
