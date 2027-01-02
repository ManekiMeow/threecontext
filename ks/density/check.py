"""Exact finite checks for the two contact bounds. Python 3.10+ standard library."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def check_concentration():
    # Decimal strings give exact rationals.
    cases = [
        ('0', '.10', '.012', '.139', 4),
        ('.10', '.14', '.023', '.110', 5),
        ('.14', '.18', '.041', '.071', 7),
        ('.18', '.20', '.0511', '.058', 7),
    ]
    for low, high, p, q, n in cases:
        low, high, p, q = map(Q, (low, high, p, q))
        for E, cap in [(high, p), (Q('.30')-low/2, q)]:
            # sqrt(cap)+sqrt(1-cap)-1 > E
            require(0 < cap < Q(1, 2) and
                    4*cap*(1-cap) > (2*E + E**2)**2, (E, cap))
        require(q < (10-n)*(1-Q('.987')**2), n)
        left = 3*n-152*p-33*q-14*n*p
        require(left > 0 and left**2 > 14**2*Q('9.1')*n*p*q, n)
    require(1-Q('.0511') > Q('.973')**2, 'heavy lower bound')
    require(18 < Q('9.1')*Q('1.987'), 'Cauchy coefficient')
    for a, bound in [(Q('.987'), Q('3.92')), (Q('.973'), Q('4.4'))]:
        r = 9-6*a
        require(bound > r and (bound-r)**2 > r*r - 9*a*a, 'common mass')
    print('Four concentration cases verified')


# For each pair of support sizes, the weights are consecutive in h.
# Keys (i,j) map to (first h, list of 10*w).
TABLE = {
    (9, 9): (2, [5, 5, 30, 30, 50, 20]),
    (9, 10): (3, [4, 15, 30, 40, 21]),
    (9, 11): (4, [3, 24, 31, 22]),
    (9, 12): (5, [10, 28, 15]),
    (9, 13): (6, [21, 4]),
    (9, 14): (7, [13]),
    (10, 10): (4, [2, 20, 30, 22]),
    (10, 11): (5, [7, 21, 23]),
    (10, 12): (6, [14, 16]),
    (10, 13): (7, [5]),
    (11, 11): (6, [16, 24]),
    (11, 12): (7, [17]),
}
W = {(i, j, h+r): Q(num, 10)
     for (i, j), (h, nums) in TABLE.items() for r, num in enumerate(nums)}
W[None] = Q(0)


def check_triangles():
    count = 0
    used = set()
    for i, j, k in combinations_with_replacement(range(9, 15), 3):
        for h, f, l in product(range(2, 8), repeat=3):
            if h+f > i or h+l > j or f+l > k:
                continue
            u = i+j+k-h-f-l
            if u > 16:
                continue
            t = ((i, j, h), (i, k, f), (j, k, l))
            used.update(t)
            require(sum(W[p] for p in t) >= 3*(17-u), t)
            count += 1
    require(used == set(W)-{None}, 'weight table')
    print(count, 'triangle cases verified')


def parameters(t):
    if t is None:
        return Q(0), ()
    i, j, h = t
    x, y = 9+h-i, 9+h-j
    require(x+y > h and h >= max(x, y), t)
    # Round each square root down to 3 decimal places.
    pieces = tuple((q, Q(isqrt(10**6*(x+y-h)//q), 1000)) for q in (x, y))
    return Q(x+y, 2), pieces


def check_pair(t, u):
    if W[t] < W[u]:
        t, u = u, t
    g, p = parameters(t)
    h, q = parameters(u)
    # Split where a positive part switches sign.
    points = {Q(0), Q(1), g/3, h/3, *(r for _, r in p+q)}
    cuts = sorted(x for x in points if 0 <= x <= 1)
    count = 0
    for lo, hi in zip(cuts, cuts[1:]):
        mid = (lo+hi)/2
        # The two minimum z-values are affine on this interval.
        r, s = (g, -3) if g > 3*mid else (Q(0), 0)
        v, w = (h, -3) if h > 3*mid else (Q(0), 0)
        # Feasibility means (9+s+w)*a <= 9-r-v.
        hi = min(hi, (9-r-v)/(9+s+w))
        if hi < lo:
            continue
        # Nonnegative polynomial 14/25*a*Z - a*(w_t*(Z-z_t)+w_u*z_t) + 4*(B_t+B_u).
        c0 = Q(0)
        c1 = 9*(Q(14, 25)-W[t]) + (W[t]-W[u])*r
        c2 = -9*(Q(14, 25)-W[t]) + (W[t]-W[u])*s
        for n, b in p+q:
            if b > mid:
                c0 += 2*n*b*b
                c1 -= 4*n*b
                c2 += 2*n
        tests = [lo, hi]
        if c2 > 0 and lo < -c1/(2*c2) < hi:
            tests.append(-c1/(2*c2))
        for a in tests:
            require(c0+a*(c1+a*c2) >= 0, (t, u, a))
        count += 1
    return count


if __name__ == '__main__':
    check_concentration()
    check_triangles()
    totals = [check_pair(t, u) for t, u in combinations_with_replacement(W, 2)]
    print(len(totals), 'flag pairs verified on', sum(totals), 'feasible intervals')
