"""T3, at most 47 edges between two tens when all mutual degrees are at most five (then e = 48, 49 have at most two missing incidences per side).
Inequality (C): sum_i p_i r_i + sum_j q_j r'_j >= 0,  r_i = (sqrt W)_ii - (1 + d_i/5 - e/100),  W = PHPH^TP, P = I - J/10.
Claim: for each side sum_{i != o} r_i < 0 for every omitted index o; since p_i <= 1/9 this contradicts (C).
W_ik = m_ik - (D_i+D_k)/10 + sum d_j^2/100 - (d_i-e/10)(d_k-e/10)/10, m = codegrees (integers), D_i = sum of the degrees of the neighbours.
(1) lambda_max(W) <= X: sqrt x <= c0 + c1 x - c2 x^2 on [0,X]; (W^2)_ii = sum_k W_ik^2 is bounded below over integers m_ik with the
    right sum.  (2) lambda_max > X: Cauchy on the other eight eigenvalues.
Everything in fractions; square roots only through squared comparisons."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import isqrt
import sys

def sqrt_up(x, den=10 ** 9):
    """rational upper bound of sqrt(x)"""
    x = F(x); n = x.numerator * den * den // x.denominator
    return F(isqrt(n) + 1, den)

def patterns(rows, cols):
    """all distributions of the missing incidences: a_i = sum over neighbours j of (5-d_j).  cols = degrees of the deficient columns"""
    # a row is described by the subset of deficient columns it meets; the column with degree d meets exactly d rows
    k = len(cols); res = set()
    for masks in product(range(1 << k), repeat=len(rows)):
        if any(sum(m >> c & 1 for m in masks) != cols[c] for c in range(k)): continue
        if k == 2 and sum(m == 3 for m in masks) >= cols[0]: continue          # the two columns would be identical
        res.add(tuple(sorted((d, sum(5 - cols[c] for c in range(k) if m >> c & 1)) for d, m in zip(rows, masks))))
    return sorted(res)

def min_square_sum(offsets, total):
    """min sum (m_k + offset_k)^2 over nonnegative integers m_k with sum m_k = total (greedy, the terms are convex)"""
    m = [0] * len(offsets)
    for _ in range(total):
        k = min(range(len(m)), key=lambda k: 2 * (m[k] + offsets[k]) + 1); m[k] += 1
    # exchange test
    for x in range(len(m)):
        for y in range(len(m)):
            if x != y and m[y] > 0: assert 2 * (m[x] + offsets[x]) + 1 >= 2 * (m[y] + offsets[y]) - 1
    return sum((a + b) ** 2 for a, b in zip(m, offsets))

def side(rows, cols, a, X, show=False):
    e = sum(rows); s2 = sum(d * d for d in list(cols) + [5] * (10 - len(cols)))
    assert e == sum(cols) + 5 * (10 - len(cols))
    b = sqrt_up(X); c2 = 1 / (2 * a * (a + b) ** 2); c1 = 1 / (2 * a) + 2 * a * a * c2; c0 = a / 2 - a ** 4 * c2
    worst = None
    for pat in patterns(rows, cols):
        D = [5 * d - x for d, x in pat]; dev = [F(d) - F(e, 10) for d, x in pat]
        off = lambda i, k: F(s2, 100) - F(D[i] + D[k], 10) - dev[i] * dev[k] / 10
        W = [pat[i][0] + off(i, i) for i in range(10)]
        tr = sum(W); c = [1 + F(d, 5) - F(e, 100) for d, x in pat]
        r = []
        for i in range(10):
            sq = W[i] ** 2 + min_square_sum([off(i, k) for k in range(10) if k != i], D[i] - pat[i][0])
            r.append(F(9, 10) * c0 + c1 * W[i] - c2 * sq - c[i])
        for o in range(10):
            v = sum(r) - r[o]
            if worst is None or v > worst[0]: worst = (v, 'small', pat, o)
        # large top eigenvalue: sum_{i != o} (sqrt W)_ii <= t(1-w) + sqrt((7.1+w)(tr-W_o-t^2(1-w))), t^2 >= X, 0 <= w <= min(.9,W_o/t^2)
        big = None
        for o in range(10):
            need = sum(c) - c[o]
            # concave in w for fixed t (linear plus square root of a product of two nonnegative linear functions: geometric mean); grid with exact enclosure
            v = large(tr - W[o], W[o], X)
            if big is None or v - need > big[0]: big = (v - need, o)
        if show: print('   ', pat, 'small', float(max(sum(r) - x for x in r)), 'large', float(big[0]))
        if worst2.get('v') is None or big[0] > worst2['v']: worst2['v'] = big[0]; worst2['pat'] = pat
    return worst, worst2['v']
worst2 = {}

def large(R, Wo, X, N=60):
    """upper bound of t(1-w)+sqrt((7.1+w)(R-t^2(1-w))) over t^2 = x >= X, 0 <= w <= min(.9, Wo/x), x(1-w) <= R  (cells, monotone bounds)"""
    top = F(0); xmax = R / F(1, 10)
    # x(1-w) <= R and w <= Wo/x give x <= R + Wo
    xmax = R + Wo; x = X; step = (xmax - X) / N
    for k in range(N):
        lo, hi = X + k * step, X + (k + 1) * step
        wm = min(F(9, 10), Wo / lo)
        for l in range(N):
            w0, w1 = wm * l / N, wm * (l + 1) / N
            inside = R - lo * (1 - w1)
            if inside < 0: continue
            v = sqrt_up(hi, 10 ** 6) * (1 - w0) + sqrt_up((F(71, 10) + w1) * inside, 10 ** 6)
            top = max(top, v)
    return top

if __name__ == '__main__':
    A = F(5, 3)
    for name, rows, cols in (('49: 4|4', [4] + [5] * 9, [4]), ('48: 44|44', [4, 4] + [5] * 8, [4, 4]), ('48: 44|3', [4, 4] + [5] * 8, [3]), ('48: 3|44', [3] + [5] * 9, [4, 4]), ('48: 3|3', [3] + [5] * 9, [3])):
        for X in (F(6), F(13, 2), F(7)):
            worst2.clear(); w, big = side(rows, cols, F(33, 20), X)
            print(name, 'X', float(X), 'patterns', len(patterns(rows, cols)), 'small eigenvalues: max sum of nine r_i', round(float(w[0]), 4), w[2], 'omitted', w[2][w[3]], '| large eigenvalue', round(float(big), 4), flush=True)
