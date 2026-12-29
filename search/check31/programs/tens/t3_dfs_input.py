"""writes for every type and pattern: degrees, a_i, sums sigma_i of A = m-2, offsets, Vmax per omitted row (exact fractions rounded upwards)"""
from fractions import Fraction as F
from t3_edges import patterns, sqrt_up, large
import sys
TYPES = (('49:4|4', [4] + [5] * 9, [4]), ('48:44|44', [4, 4] + [5] * 8, [4, 4]), ('48:44|3', [4, 4] + [5] * 8, [3]), ('48:3|44', [3] + [5] * 9, [4, 4]), ('48:3|3', [3] + [5] * 9, [3]))
a = F(33, 20); X = F(71, 10); b = sqrt_up(X); c2 = 1 / (2 * a * (a + b) ** 2); c1 = 1 / (2 * a) + 2 * a * a * c2; c0 = a / 2 - a ** 4 * c2
# sqrt x <= c0 + c1 x - c2 x^2 on [0, X]: identity (sqrt x - a)^2 >= (x-a^2)^2/(a+b)^2 for sqrt x <= b
with open('t3_dfs_in.txt', 'w') as f:
    for name, rows, cols in TYPES:
        e = sum(rows); s2 = sum(d * d for d in list(cols) + [5] * (10 - len(cols))); wl = None
        for pat in patterns(rows, cols):
            D = [5 * d - x for d, x in pat]; dev = [F(d) - F(e, 10) for d, x in pat]
            off = lambda i, k: F(s2, 100) - F(D[i] + D[k], 10) - dev[i] * dev[k] / 10       # W_ik = m_ik + off
            W = [pat[i][0] + off(i, i) for i in range(10)]; c = [1 + F(d, 5) - F(e, 100) for d, x in pat]; tr = sum(W)
            vm = []
            for o in range(10):
                l = large(tr - W[o], W[o], X) - (sum(c) - c[o]); wl = l if wl is None else max(wl, l)
                vm.append(sum(F(9, 10) * c0 + c1 * W[i] - c2 * W[i] ** 2 - c[i] for i in range(10) if i != o) / c2)
            f.write(name + '\n' + ' '.join(str(d) for d, _ in pat) + '\n' + ' '.join(str(x) for _, x in pat) + '\n')
            f.write(' '.join(repr(float(c[i])) for i in range(10)) + '\n' + ' '.join(repr(float(W[i])) for i in range(10)) + '\n')
            f.write(' '.join(repr(float(v) + 1e-9) for v in vm) + '\n')
            f.write(' '.join(repr(float(off(i, k) + 2)) for i in range(10) for k in range(10)) + '\n')          # offset of A = m - 2
        print(name, 'large eigenvalue bound (must be negative)', float(wl)); assert wl < 0
