"""T3, 48 or 49 edges between two tens with all degrees 3,4,5 are impossible.  Second program, exact (integers and fractions only in decisions).
(C)  sum p_i r_i + sum q_j r'_j >= 0,  r_i = (sqrt W)_ii - c_i,  c_i = 1 + d_i/5 - e/100,  W = P H P H^T P,  P = I - J/10.
Shown: sum_{i != o} r_i < 0 for every row o, for every matrix H of the types below (the list of types is closed under transposition);
as 0 <= p_i <= 1/9 and sum p = 1 this contradicts (C).
A) lambda_max(W) = t^2 > X = 71/10:  sum_{i != o} (sqrt W)_ii <= t(1-w) + s(71/10+w)/2 + (R - t^2(1-w))/(2s),  R = tr W - W_oo,
   w <= min(9/10, W_oo/t^2), any s > 0;  for s <= sqrt X this decreases in t, and at t^2 = X it is linear in w: two end points.
B) lambda_max(W) <= X:  sqrt x <= c0 + c1 x - c2 x^2 on [0,X] and W 1 = 0 give (sqrt W)_ii <= 9c0/10 + c1 W_ii - c2 sum_k W_ik^2.  All
   symmetric integer matrices of codegrees with the right row sums for which this does not already give a negative sum are listed;
   for each of them sqrt W <= Y is certified by Y^2 - W > 0 (operator monotonicity), Y rational."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, floor
import numpy as np, sys, random
def up(x, den=10 ** 8):
    x = F(x); return F(isqrt(x.numerator * den * den // x.denominator) + 1, den)
def pd(M):
    a = [r[:] for r in M]; n = len(a)
    for k in range(n):
        if a[k][k] <= 0: return False
        for i in range(k + 1, n):
            f = a[i][k] / a[k][k]
            for j in range(k, n): a[i][j] -= f * a[k][j]
    return True
X = F(71, 10); B = up(X); a = F(33, 20); c2 = 1 / (2 * a * (a + B) ** 2); c1 = 1 / (2 * a) + 2 * a * a * c2; c0 = a / 2 - a ** 4 * c2
low = F(266, 100); assert low ** 2 < X          # s <= 2.66 < sqrt X
def pats(rows, cols):
    k = len(cols); out = set()
    for ms in product(range(1 << k), repeat=10):
        if any(sum(m >> c & 1 for m in ms) != cols[c] for c in range(k)): continue
        if k == 2 and sum(m == 3 for m in ms) == cols[0]: continue                 # two equal columns: merged, nine events facing ten
        out.add(tuple(sorted((d, sum(5 - cols[c] for c in range(k) if m >> c & 1)) for d, m in zip(rows, ms))))
    return sorted(out)
class Pat:
    def __init__(s, rows, cols, pat):
        e = sum(rows); s.e = e; s2 = sum(x * x for x in cols) + 25 * (10 - len(cols)); s.d = [x for x, _ in pat]; s.D = [5 * x - y for x, y in pat]
        # W_ik = m_ik + off_ik, off_ik = s2/100 - (D_i+D_k)/10 - (d_i-e/10)(d_k-e/10)/10
        s.off = [[F(s2, 100) - F(s.D[i] + s.D[k], 10) - (s.d[i] - F(e, 10)) * (s.d[k] - F(e, 10)) / 10 for k in range(10)] for i in range(10)]
        s.Wd = [s.d[i] + s.off[i][i] for i in range(10)]; s.c = [1 + F(x, 5) - F(e, 100) for x in s.d]
        s.I = [[int(1000 * x) for x in r] for r in s.off]; assert all(1000 * s.off[i][k] == s.I[i][k] for i in range(10) for k in range(10))
        s.vm = [sum(F(9, 10) * c0 + c1 * s.Wd[i] - c2 * s.Wd[i] ** 2 - s.c[i] for i in range(10) if i != o) / c2 for o in range(10)]
        s.VM = [floor(v * 10 ** 6) for v in s.vm]
        s.hi = [[s.d[i] - 1 if s.d[i] == s.d[k] else min(s.d[i], s.d[k]) for k in range(10)] for i in range(10)]     # rows pairwise different
    def large(s):
        worst = None
        for o in range(10):
            R = sum(s.Wd) - s.Wd[o]; w = min(F(9, 10), s.Wd[o] / X); need = sum(s.c) - s.c[o]; bestv = None
            for q in range(60, 267):
                t = F(q, 100); v = max(B * (1 - z) + t * (F(71, 10) + z) / 2 + (R - X * (1 - z)) / (2 * t) for z in (F(0), w))
                if bestv is None or v < bestv: bestv = v
            worst = bestv - need if worst is None else max(worst, bestv - need)
        return worst
    def lists(s):
        """rows in the order 9,8,...,0; bound: for each open row the exact minimum over integer completions of its free entries"""
        m = [[None] * 10 for _ in range(10)]; res = [s.D[i] - s.d[i] for i in range(10)]; found = []; s.nodes = 0; I = s.I
        def rowmin(i):
            free = [k for k in range(10) if k != i and m[i][k] is None]; v = sum((1000 * m[i][k] + I[i][k]) ** 2 for k in range(10) if k != i and m[i][k] is not None)
            left = res[i]
            if left < 0: return None
            z = {k: 0 for k in free}
            for _ in range(left):
                cand = [(2000 * (1000 * z[k] + I[i][k]) + 10 ** 6, k) for k in free if z[k] < s.hi[i][k]]
                if not cand: return None
                z[min(cand)[1]] += 1
            return v + sum((1000 * z[k] + I[i][k]) ** 2 for k in free)
        def alive():
            r = [rowmin(i) for i in range(10)]
            return None not in r and any(sum(r) - r[o] <= s.VM[o] for o in range(10))
        def rec(i, k):
            if k < 0:
                if res[i]: return
                i -= 1; k = i - 1
                if i <= 0:
                    if i == 0 and res[0] == 0 and alive(): found.append([[s.d[x] if x == y else m[x][y] for y in range(10)] for x in range(10)])
                    return
            for v in range(min(s.hi[i][k], res[i], res[k]) + 1):
                m[i][k] = m[k][i] = v; res[i] -= v; res[k] -= v; s.nodes += 1
                if alive(): rec(i, k - 1)
                m[i][k] = m[k][i] = None; res[i] += v; res[k] += v
        # labelled enumeration would repeat equal rows; symmetry: rows of the same kind (d,D) sorted by their entry towards row 9 only
        if alive(): s.rec9(m, res, alive, rec)
        return found
    def rec9(s, m, res, alive, rec):
        def go(k):
            if k < 0:
                if res[9] == 0: rec(8, 7)
                return
            top = min(s.hi[9][k], res[9], res[k])
            if k < 8 and (s.d[k], s.D[k]) == (s.d[k + 1], s.D[k + 1]): top = min(top, m[9][k + 1])
            for v in range(top + 1):
                m[9][k] = m[k][9] = v; res[9] -= v; res[k] -= v; s.nodes += 1
                if alive(): go(k - 1)
                m[9][k] = m[k][9] = None; res[9] += v; res[k] += v
        go(8)
    def leaf(s, M):
        W = [[M[i][k] + s.off[i][k] for k in range(10)] for i in range(10)]; assert all(sum(r) == 0 for r in W)
        w, U = np.linalg.eigh(np.array(W, dtype=float))
        if w[0] < -1e-6:                                                    # not a Gram matrix: exact negative value
            z = [F(int(round(x * 1000))) for x in U[:, 0]]; assert sum(z[i] * W[i][k] * z[k] for i in range(10) for k in range(10)) < 0; return None
        Yf = (U * np.sqrt(np.maximum(w, 0))) @ U.T + 1e-3 * np.eye(10); Y = [[F(int(round((Yf[i][k] + Yf[k][i]) / 2 * 10 ** 9)), 10 ** 9) for k in range(10)] for i in range(10)]
        assert pd(Y) and pd([[sum(Y[i][l] * Y[l][k] for l in range(10)) - W[i][k] for k in range(10)] for i in range(10)])
        r = [Y[i][i] - s.c[i] for i in range(10)]; return sum(r) - min(r)
if __name__ == '__main__':
    TYPES = (('49: 4|4', [4] + [5] * 9, [4]), ('48: 44|44', [4, 4] + [5] * 8, [4, 4]), ('48: 44|3', [4, 4] + [5] * 8, [3]), ('48: 3|44', [3] + [5] * 9, [4, 4]), ('48: 3|3', [3] + [5] * 9, [3]))
    # numerical test of the formulas for W and of the quadratic bound on random matrices of each type
    rng = random.Random(1)
    for name, rows, cols in TYPES:
        cd = cols + [5] * (10 - len(cols)); ok = 0
        while ok < 200:
            H = np.zeros((10, 10), int); left = cd[:]
            for i in range(10):
                c = sorted(range(10), key=lambda j: (-left[j], rng.random()) if rng.random() < .9 else (0, rng.random()))[:rows[i]]
                for j in c: H[i, j] = 1; left[j] -= 1
            if any(left): continue
            ok += 1; pat = [(rows[i], sum(5 - cd[j] for j in range(10) if H[i, j])) for i in range(10)]; q = Pat(rows, cols, pat); Pm = np.eye(10) - .1
            W = Pm @ H @ Pm @ H.T @ Pm; assert np.abs(W - ((H @ H.T) + np.array(q.off, float))).max() < 1e-9
            w, U = np.linalg.eigh(W); r = ((U * np.sqrt(np.maximum(w, 0))) * U).sum(1) - np.array(q.c, float); assert r.sum() - r.min() < 0
            if w[-1] <= float(X): assert (r + np.array(q.c, float) <= .9 * float(c0) + float(c1) * np.diag(W) - float(c2) * (W ** 2).sum(1) + 1e-9).all()
    for name, rows, cols in TYPES:
        P = pats(rows, cols); lg = None; n = nd = nsd = 0; top = None
        for pat in P:
            q = Pat(rows, cols, pat); l = q.large(); lg = l if lg is None else max(lg, l)
            L = q.lists(); nd += q.nodes
            for M in L:
                n += 1; v = q.leaf(M)
                if v is not None: nsd += 1; top = v if top is None else max(top, v)
        print(name, 'patterns', len(P), '| A) largest', float(lg), '| B) matrices', n, 'semidefinite', nsd, 'nodes', nd, 'largest sum of nine r_i <=', None if top is None else float(top), flush=True)
        assert lg < 0 and (top is None or top < 0)
