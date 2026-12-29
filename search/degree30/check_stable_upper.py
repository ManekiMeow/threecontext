"""Small rational checks for 119-upper-stability.md. Run with python -S."""

from fractions import Fraction


def f(x):
    return Fraction(str(x))


def quadr_positive(poly, interval=None):
    """Given a quadratic, verify positivity on the interval or the line."""
    c = poly(f(0))
    b = (poly(f(1)) - poly(f(-1))) / 2
    a = poly(f(1)) - b - c
    if interval is None:
        assert a > 0 and b * b < 4 * a * c
    else:
        l, r = interval
        assert poly(l) > 0 and poly(r) > 0
        if a > 0 and l < -b / (2 * a) < r:
            assert b * b < 4 * a * c


def projection():
    s = f(0.001)
    # Spread budget and coupling.
    assert f(0.501) < f(1.499) * f(0.58) ** 2
    assert f(0.501) < f(0.499) * f(1.01) ** 2
    assert f(0.501) < 2 * f(0.499) * f(0.72) ** 2
    assert f(0.501) * (1 / f(1.499) + 1 / f(0.499)) < 4 * f(0.59) ** 2
    l, h = f(0.249), f(0.751)
    for k in (l, f(0.501)):
        assert 2 * (l + k) * (1 - h + f(0.5) - k) > f(0.37)
    assert 2 * (f(0.499) + f(0.749)) * (f(0.499) - f(0.251)) > f(0.6)
    assert 2 * (f(0.499) + l) * (f(0.499) + f(0.499) - f(0.501)) > f(0.74)
    assert 2 * (1 - h) * (1 + f(0.749) - f(0.501)) > f(0.6)
    assert 2 * (1 - f(0.501)) * (1 + l - f(0.501)) > f(0.74)
    assert f(0.501) / f(0.37) < f(1.355)
    assert 1 + 2 * f(0.72) ** 2 < f(2.1)
    assert (f(0.59) + f(1.01) / 2) / f(1.997) < f(0.55)
    assert (f(2.1) + f(3.01) * f(1.355)) / f(1.997) + f(1.355) < 5
    assert 1 / (4 * l * (1 - l)) < f(1.16) ** 2
    quadr_positive(lambda x: f(0.31) * x * x + f(0.002) - (f(0.55) * x + f(0.005)) ** 2)
    assert f(1.00001) * (f(1.355) + f(1.16) ** 2 * f(0.002)) < f(1.36)
    assert f(1.00001) * f(1.16) ** 2 * f(0.312) < f(0.42)
    assert 1 - f(1.36) * s * s > (1 - f(0.7) * s * s) ** 2
    assert 2 / (2 - f(0.7) * s * s) < f(1.00001)
    assert f(1.36) < f(1.17) ** 2

    # Derivative and displacement bounds.
    assert 1 / (4 * (1 - h * h)) < f(0.76) ** 2
    assert 1 / (4 * (1 - h * h) ** 3) < f(1.8) ** 2
    assert f(0.76) * f(0.72) < f(0.55) and 4 * h * h < 3

    def disp(a, b, top):
        assert f(1.36) * (f(a) ** 2 + f(b) ** 2 / f(0.94)) < f(top) ** 2

    disp(1, 0.55, 1.35)
    disp(0.5, 0.36, 0.75)
    d = f(0.00236)
    assert f(0.00059) / f(0.25) == d
    assert 1 / (1 - d) ** 2 < f(1.0048) and (1 + d) ** 2 < f(1.0048)
    assert 2 * f(0.00117) * f(1.0048) < f(0.0024)
    t = 8 * f(0.7) * s * s * 3 / 16
    assert t < f(0.000002)
    assert (t + 4 * f(1.25) ** 2 * f(0.00117) ** 2) * (1 + d) ** 2 + 4 * f(0.00072) ** 2 < f(
        0.000013
    )
    assert f(0.0048) * f(0.75) + f(0.0024) * f(0.867) + f(0.000013) < f(0.0058)
    assert f(0.0048) * f(0.76) + f(0.0024) * f(0.867) + f(0.000002) < f(0.0058)
    assert f(0.75) < f(0.867) ** 2
    assert f(0.0024) ** 2 / 4 + f(0.000002) < f(0.000004)
    assert f(0.0024) ** 2 * 13 / 32 + f(0.000002) < f(0.000005)
    for x, u in ((0.006, 0.0063), (0.028, 0.02858), (0.075, 0.0762)):
        gap = f(u) - f(1.0048) * f(x) - f(0.000002)
        assert gap > 0 and gap**2 > f(0.0024) ** 2 * f(u)

    # §3. Every irrationality here occurs in a squared off-diagonal.
    def terms(k):
        a, b = [
            k * k * (1 + sign * k) / 2 - f(1) / 16 - (f(0.5) + sign * k) ** 2 / 32
            for sign in (1, -1)
        ]
        off2 = k**4 * (1 - k * k) / 4
        da, db = [k + sign * 3 * k * k / 2 - (k + sign * f(0.5)) / 16 for sign in (1, -1)]
        doff2 = k * k * (1 - f(1.5) * k * k) ** 2 / (1 - k * k)
        return a * a + off2, b * b + off2, (a + b) ** 2 * off2, da, db, doff2

    def cap(x, y, z, c):
        assert c >= max(x, y) and (c - x) * (c - y) >= z

    lo, mi, hi = map(terms, (f(0.25), f(0.5), f(0.75)))
    cap((lo[0] + 3 * hi[1]) / 4, lo[1], lo[2] / 4, f(0.164) ** 2)
    for sign in (1, -1):
        for orientation in (1, -1):
            cap(
                orientation * (lo[3] + 3 * sign * hi[4]) / 4,
                orientation * lo[4],
                lo[5] / 4,
                f(0.282),
            )
    assert mi[1] < f(0.1083) ** 2 and mi[4] == f(0.125)
    assert f(0.282) * f(0.59) < f(0.17)
    assert f(0.1083) ** 2 + f(0.0252) * f(0.164) ** 2 < f(0.112) ** 2
    assert f(0.125) * f(0.72) + f(0.0252) * f(0.17) < f(0.095)
    assert 2 * h + h * h * f(0.76) + f(1.251) / 16 < f(2.1)
    assert 2 + 4 * h * f(0.76) + h * h * f(1.8) + f(1) / 16 < 6
    assert f(0.7) * f(1.17) ** 2 + 2 * f(1.17) * f(2.1) * f(0.72) + 3 * f(0.72) ** 2 < f(6.2)
    disp(0.328, 0.17, f(0.45) - f(0.0062))
    disp(0.224, 0.095, f(0.30) - f(0.0062))


def rows():
    def F(x):
        return 162 * x / (64 - 37 * x)

    quadr_positive(lambda x: 37 * (1 - 37 * x / 64) ** 2 - 36 * (1 - x))
    assert f(0.45) * 37 * f(0.001) < f(0.017)
    assert f(0.30) * 37 * f(0.001) == f(0.0111)

    # Operators in the residual A basis conjugated by diag(1,sqrt(15)).
    def mul(A, B):
        return tuple(
            sum(A[2 * i + k] * B[2 * k + j] for k in range(2)) for i in range(2) for j in range(2)
        )

    D = (0, -f(15) / 16, -f(1) / 16, f(1) / 8)
    for inv, a, b, c in ((f(20) / 9, 25, 40, 20), (4, 45, 36, 36)):
        Wi = (f(4) / 3, 0, 0, inv)
        rhs = (3 * f(a) / 4, -15 * f(c) / 8, -f(c) / 8, f(a + b) / 4)
        assert tuple(144 * x for x in mul(mul(D, Wi), D)) == rhs

    assert f(0.0048) * f(0.075) + f(0.000005) < f(0.00037)
    assert 65 * f(0.00037) < f(0.025)
    assert 1 - 24 * f(0.00135) - f(0.0058) == f(0.9618)
    assert (f(0.9618) - f(0.075)) / (1 + 80 * f(0.075) + 81 * f(0.0012)) - f(0.0058) > f(0.118)
    assert ((f(0.068) + f(0.00037)) * (f(1) / 3 + f(0.0058) / f(0.48))) < f(0.154) ** 2
    assert 2 * f(0.00135) / f(0.489) + f(0.154) < f(0.1608)
    assert f(0.489) ** 2 < f(0.24) and f(0.1608) ** 2 < (1 - f(0.068)) / 36
    # §5.
    assert (4 * f(0.863) - 1) ** 2 > 6
    assert f(0.863) - f(1) / 12 < f(0.78)
    assert f(0.863) * f(0.00058) + f(0.00135) < f(0.0019)
    q = f(1) / 3 + f(0.78) * f(0.028) + f(0.0019)
    assert 3 - (1 - f(0.028)) / q < f(0.278)
    assert F(f(0.028)) + f(0.017) < 1 and F(f(0.278)) + f(0.051) < f(0.9)
    assert 5 * f(0.0063) ** 2 < 4 * f(0.0071) ** 2
    assert 2 * (f(0.9618) - f(0.006)) / (f(1.025) + 64 * f(0.006) + 20 * f(0.0071)) > f(1.2)
    for x in map(f, [0, 0.006]):
        assert F(x) + f(0.0111) < f(0.012) + 4 * x < f(0.1)
    for x in map(f, [0.006, 0.028]):
        assert F(x) + f(0.017) < 6 * x
    assert 4 * (f(0.9618) - f(0.028)) / (f(1.025) + 64 * f(0.028)) > f(1.2)

    # §6.
    l, h = f(0.028), f(0.1)
    for x in (l, h):
        assert F(2 * x) + f(0.017) < 6 * x
    for a, b, c in ((0.98, 1, 0.000013), (1.6, 1.63, 0.000013)):
        gap = f(b) - f(1.0048) * f(a) - f(c) / l
        assert gap > 0 and gap**2 > f(0.0024) ** 2 * f(a) / l
    assert (f(1.6) - f(0.98)) / f(0.8) == f(0.775)
    for j in (f(0.00035), f(0.775) * l):
        assert j * (f(4.9) * l - 6 * j - f(0.0024)) > f(0.006) ** 2 + f(0.0012) ** 2
    assert f(0.00035) + f(0.00072) + f(0.00117) * f(0.4) + f(1.25) * f(0.00117) ** 2 < f(0.00156)
    quadr_positive(lambda x: 4 * x - 12 * f(0.00078) * (1 - x) - f(1.21) * x * (3 + x), (l, h))
    quadr_positive(
        lambda x: 1 - f(1.63) * x - (3 - 4 * x) * (f(1) / 3 - f(1.63) * x / 12 + f(0.00078)), (l, h)
    )
    assert (75 * f(1.6) - 65 * f(0.98) * f(1.21)) * h / 2 + 10 * f(0.0058) < f(9) / 4
    assert (f(5) / 16) ** 2 + (f(9) / 4 - 8) / 192 == f(13) / 192
    assert (1 - f(1.63) * h) / (1 - h) == f(0.93)
    assert f(0.93) * (f(2) / 3 - f(0.00078)) ** 2 > 6 * (f(0.2603) + f(0.00135)) ** 2
    assert f(0.2603) ** 2 > f(13) / 192

    # §7.
    m = f(0.075)
    assert f(1.2) / (10 * f(1.6)) == m
    assert f(0.00037) / 2 + f(0.00135) < f(0.00155)
    q = lambda x: f(1) / 3 + 5 * x / 12 + f(0.00155)
    b = lambda x: 3 - (1 - x) / q(x)
    assert (q(m) + 5 * (1 - m) / 12) / q(m) ** 2 > 3
    assert b(m) - 2 * m < f(0.324) and F(f(0.324)) + f(0.017) < 1 + 5 * l
    assert F(2 * m) + F(b(m) - 3 * m) + f(0.034) - m < f(1.11)
    assert F(f(0.324)) < f(3.2) * f(0.324)
    assert f(3.2) * b(m) + f(0.051) - 6 * m < f(1.12)
    quadr_positive(
        lambda x: 2 * (f(0.9618) - x) - (f(1.2) - f(12.8) * x) * (f(1.025) + 64 * x), (f(0.068), m)
    )
    quadr_positive(
        lambda x: 2 * (f(0.9618) - x)
        - (f(1.2) - f(12.8) * x) * (f(1.025) + 64 * x - 40 * ((1 - x) / f(2.47) - q(x)))
    )
    for x in (l, f(0.068)):
        assert 2 * F(x) + F(f(0.53) - 2 * x) + f(0.051) + 2 * x < 2
    quadr_positive(lambda x: 3 * (f(0.9618) - x) + (f(11.2) * x - f(1.2)) * (f(1.025) + 64 * x))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    projection()
    rows()
    print("Upper-endpoint stability, residual matrix bounds and rational comparisons verified")
