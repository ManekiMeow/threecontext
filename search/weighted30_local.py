"""Exact bounds in exclusions/18-weighted-local.md, using the standard library."""
from fractions import Fraction as F

DELTA = F(1, 200)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def plus(c):
    return c + DELTA*abs(c)


def pair(label, w, u, v, b, c, cases):
    # Rows have weights -u and -v. Solve for the shared vectors on each side.
    a = [dot(x, x) + 2*dot(w, x) for x in (u, v)]
    det = u[0]*v[1] - u[1]*v[0]
    assert dot(b[0], c[1]) == dot(b[1], c[0]) == 0
    sides = []
    for left, right in (b, c):
        h, k = dot(u, left), dot(v, right)
        both = (F(v[1]*h - u[1]*k, det), F(u[0]*k - v[0]*h, det))
        assert dot(u, both) == h and dot(v, both) == k
        a[0] -= 2*h
        a[1] -= 2*k
        row = [plus(dot(x, x) - 2*dot(w, x)) for x in (left, right, both)]
        sides.append(row)
    (bi, bj, bs), (ci, cj, cs) = sides
    dm, dn = bs-bi-bj, cs-ci-cj
    if label in ("I", "II", "III", "IV"):
        assert dm <= 0 and dn <= 0
        if label in ("I", "II"):
            assert min(bi, bj, ci, cj) >= 0
        if label == "III":
            assert bj >= 0 and cj == 0
    if label == "V":
        assert dn >= 0
    if label == "VI":
        assert dm <= 0 <= dn
    if label == "VII":
        assert dm == dn < 0
    if label == "IX":
        assert dm >= 0 >= dn
    for d, e, f, g, m, n in cases:
        upper = (10*dot(w, w) + sum(map(plus, a))
                 + dot([bi, ci, bj, cj, dm, dn], [d, e, f, g, m, n]))
        print(f"{label} at {d}{e}/{f}{g} ({m},{n}): {upper}")
        assert upper < 0


def pairs():
    pair("I", (5, 0), (10, 6), (10, -6), ((6, 5), (6, -5)),
         ((6, F(36, 5)), (6, -F(36, 5))), [(4, 3, 4, 3, 2, 2)])
    pair("II", (2, 3), (6, 2), (2, 9), ((5, 0), (0, 6)), ((7, 0), (0, 7)),
         [(4, 3, 3, 4, 2, 3), (4, 2, 3, 4, 2, 2)])
    pair("III", (7, 4), (15, 3), (1, 12), ((12, 0), (-1, 9)), ((12, F(4, 3)), (0, 8)),
         [(4, 4, 3, 4, 2, 2)])
    pair("IV", (5, 0), (6, 5), (6, -5), ((4, 4), (4, -4)), ((4, 4), (4, -4)),
         [(4, 4, 4, 4, 2, 2)])
    pair("V", (8, 0), (14, 17), (14, -17), ((11, 12), (11, -12)),
         ((8, F(22, 3)), (8, -F(22, 3))), [(2, 4, 2, 4, 0, 1)])
    pair("VI", (4, 0), (10, 8), (10, -8), ((6, 8), (6, -8)),
         ((5, F(15, 4)), (5, -F(15, 4))), [(2, 4, 2, 4, 1, 4)])
    pair("VII", (3, 0), (7, 6), (7, -6), ((5, 5), (3, -3)),
         ((3, 3), (5, -5)), [(2, 4, 4, 2, 0, 2)])
    pair("VIII", (3, 4), (10, -2), (2, 18), ((8, 0), (F(3, 2), 9)),
         ((5, -F(5, 6)), (0, 13)), [(2, 4, 4, 2, 0, 1)])
    pair("IX", (4, 0), (6, 5), (6, -5), ((5, 3), (5, -3)),
         ((3, 5), (3, -5)), [(4, 3, 4, 3, 1, 2)])


def group(a, b, d, e):
    def coeff(t):
        x = F(30*a - 5*b*t, 30 - t)
        y = b - x/5
        assert 30*x + 5*t*y == 30*a and 5*x + 25*y == 25*b
        return plus(x*x - 18*x + t*(y*y - 16*y))
    base = (d-4)*coeff(0) + 4*coeff(1) + 2*(e-2)*plus(b*b-16*b)
    return base, coeff(0) - 2*coeff(1) + coeff(2)


def triple():
    w = (9, 8, 8)
    rows = [(30, 5, 5), (5, 25, 0), (5, 0, 25)]
    a = [dot(x, x) + 2*dot(w, x) - 2*x[i]*(44 if i == 0 else 36)
         for i, x in enumerate(rows)]
    b0, b1 = group(21, 19, 4, 3)
    c0, c1 = group(23, 17, 3, 4)
    assert b1 > c1 > 0
    upper = 10*dot(w, w) + sum(map(plus, a)) + b0 + c0 + b1 + 2*c1
    print(f"3 rows: {upper}")
    assert upper < 0


def four():
    rho = F(".0082")
    for tau, count in [(-F(1, 8), 1), (F(1, 8), 2)]:
        v = 6/(3+tau)
        assert v*(3+tau) == 6
        a, b = tau**2 + 2*tau, 2*v*v - 4*v
        assert b == -24*tau/(3+tau)**2 and 2*a < 10
        upper = 10*rho + 2*(1-rho)*a + count*(b+rho*abs(b))
        print(f"Four rows, k={count}: {upper}")
        assert upper < 0
    assert 2*(1-rho) > 10-9*(1-rho)


def deficit():
    D, d, Q = F(1, 81), F(1, 162), F(20, 3)
    assert (Q-3*(2-d))**2 - 10*d*Q == F(169, 2916) > 0
    assert 2*(Q-6) > 10*d and 6*(Q-3*(2-d)) < 10*Q
    lo = 1-9*d/8
    assert lo == F(143, 144) and 11*(1-9*D/8) > 10
    a = F(1, 10)
    unmarked = 3*a/2
    coeff = unmarked**2 + 2*unmarked
    assert coeff == F(129, 400)
    cost = (-12*a+2*coeff)*lo + (2+a)*a*F(20, 9)
    assert cost == -F(811, 9600) < -5*D
    for private, b, c in [(0, F(48, 23), F(48, 23)), (a, F(6288, 2875), F(6012, 2875))]:
        assert 3*b-c/8 == 3*(2+private) and 3*c-b/8 == 6
        change = -F(15, 64)*(2-9*D/8) + (b*b-2*b+c*c-2*c)*F(10, 9)
        if private:
            change -= coeff*lo
        else:
            assert change == -F(50555, 812544)
        assert change < -5*D
    print("Combined probability of two far pairs is below 2/5 - 1/810.")


def bounds():
    lo, hi = (1-DELTA)/10, (1+DELTA)/10
    err = F(".071")
    assert (1-lo)*DELTA < 9*lo*err**2
    assert 2*lo > 1-9*lo
    assert 2*hi < (1-hi)/3 - err/2 < (1-lo)/3 + err/2 < 4*lo
    assert (1-DELTA)*F(7, 6) > 1+9*DELTA
    assert (1-DELTA)*(F(31, 30) - F(3, 2)*DELTA) > 1
    for d, e, r in [(2, 3, 5), (2, 5, 3), (3, 5, 2)]:
        assert d*abs(F(1, d*d)-F(1, r*r)) + e*abs(F(1, e*e)-F(1, r*r)) <= F(3, 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    four()
    deficit()
    bounds()
    pairs()
    triple()
