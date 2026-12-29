from functools import lru_cache
from itertools import combinations
from math import comb
def count(k, n=10):
    """number of n x n 0-1 matrices with all row and column sums k: rows one by one, state = number of columns with each residual"""
    @lru_cache(None)
    def f(rows, st):
        if rows == 0: return int(all(st[r] == 0 for r in range(1, k + 1)))
        tot = 0
        def rec(r, left, cur, new):
            nonlocal tot
            if r == 0:
                if left == 0: tot += cur * f(rows - 1, tuple(new))
                return
            for t in range(min(left, st[r]) + 1):
                nw = list(new); nw[r] -= t; nw[r - 1] += t; rec(r - 1, left - t, cur * comb(st[r], t), nw)
        rec(k, k, 1, list(st)); return tot
    return f(n, tuple([0] * k + [n]))
for k in (3, 4): print(k, count(k))
