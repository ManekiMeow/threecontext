"""Moment SDP with context budgets.  x, x' in X; words in projections X, Y, Z acting on x^, x'^ (X fixes both), psi fixed by all.
Fixed (c, c').  Moments m(i, w, j) = Re<x_i|w|x_j> (unit vectors g), w reduced.  Constraints: moment matrix (level L) PSD;
triangle-freeness m(i, YZ, i) = 0; hypothesis m(0, YZ, 1) = 0; budgets for contexts with 10 events:
Pi_K (1 + 8P - 4(F-3/2)^2) Pi_K >= 0 on words starting with K.   Reports the optimal slack t (t < 0: infeasible)."""
import os, sys, itertools, time; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp

def red(w):
    out = []
    for l in w:
        if not out or out[-1] != l: out.append(l)
    if out and out[0] == "X": out = out[1:]
    if out and out[-1] == "X": out = out[:-1]
    return "".join(out)

class Mom:
    def __init__(self, c):
        self.c = c; self.s = np.sqrt(np.array(c)); self.var = {}
    def key(self, i, w, j):
        w = red(w); a = (i, w, j); b = (j, w[::-1], i); return min(a, b)
    def m(self, i, w, j):
        k = self.key(i, w, j)
        if k[1] == "": return 1.0 if k[0] == k[2] else 0.0
        if k not in self.var: self.var[k] = cp.Variable()
        return self.var[k]

def words(L):
    W = [""]; cur = ["Y", "Z"]; W += cur
    for _ in range(L-1):
        cur = [l + w for w in cur for l in "XYZ" if l != w[0]]; W += cur
    return W

def solve(c, L=2, hyp=("YZ",), budgets="XYZ", Lloc=None, extra=None):
    M = Mom(c); s = M.s; idx = [(w, i) for w in words(L) for i in range(len(c))]
    n = len(idx)
    rows = [[1.0] + [s[i] for (w, i) in idx]]
    for (w, i) in idx:
        rows.append([s[i]] + [M.m(i, w[::-1] + v, j) for (v, j) in idx])
    G = cp.bmat(rows); con = []
    t = cp.Variable()
    con += [G - t*np.eye(n+1) >> 0]
    for i in range(len(c)): con += [M.m(i, "YZ", i) == 0]
    for h in hyp: con += [M.m(0, h, 1) == 0]
    # budgets
    for K in budgets:
        vecs = [(w, i) for (w, i) in idx if ((w[:1] == K) or (w == "" and K == "X")) and len(w) + 1 <= L]
        if not vecs: continue
        def e2(i, wl, wr, j):
            # <wl x_i| 1 - 4(F-3/2)^2 |wr x_j> ,  (F-3/2)^2 = F^2 - 3F + 9/4,  F^2 = sum_{A,B} AB
            L_ = wl[::-1]
            tot = -8.0 * M.m(i, L_ + wr, j)
            for A in "XYZ":
                tot = tot + 12.0 * M.m(i, L_ + A + wr, j)
                for B in "XYZ": tot = tot - 4.0 * M.m(i, L_ + A + B + wr, j)
            return tot
        R = [[e2(i, w, v, j) + 8*s[i]*s[j] for (v, j) in vecs] for (w, i) in vecs]
        con += [cp.bmat(R) >> 0] if len(vecs) > 1 else [R[0][0] >= 0]
    if extra: con += extra(M)
    pr = cp.Problem(cp.Maximize(t), con + [t <= 1]); pr.solve(solver=cp.CLARABEL)
    return pr.status, pr.value

if __name__ == "__main__":
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    for (u, up) in ((0.1, 0.1), (0.19, 0.19), (0.22, 0.22), (0.3, 0.3), (0.5, 0.5), (0.64, 0.05), (0.64, 0.3), (0.05, 0.64)):
        c = ((1-u)/9, (1-up)/9); t0 = time.time()
        r0 = solve(c, L, hyp=(), budgets="XYZ"); r1 = solve(c, L, hyp=("YZ",), budgets=""); r2 = solve(c, L, hyp=("YZ",), budgets="XYZ")
        print("u %.2f u' %.2f | no hyp + budgets: %+.4f | hyp, no budgets: %+.4f | hyp + budgets: %+.4f   (%.1fs)" % (u, up, r0[1], r1[1], r2[1], time.time()-t0), flush=True)
