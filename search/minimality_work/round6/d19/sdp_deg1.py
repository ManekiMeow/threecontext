"""Local SDP: x in X with N_Y(x) = {y}, x' in N_X(y), x' != x.  Maximise c_x + c_x' for each lambda = c_x/c_y.
Vectors (unnormalised, hat g = s g, real wlog): 0 psi, 1 x, 2 y, 3 x', 4 Pi_Y x', 5 Pi_X y, 6 Pi_Z x, 7 Pi_Z y, 8 Pi_Z x'."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp, sys

def solve(lam, extra=True, obj="sum", verbose=False):
    G = cp.Variable((9, 9), symmetric=True)
    con = [G >> 0, G[0, 0] == 1]
    for i in (1, 2, 3): con += [G[0, i] == G[i, i]]
    cx, cy, cxp = G[1, 1], G[2, 2], G[3, 3]
    # projections: <psi|Pi g> = c, <g|Pi g> = |Pi g|^2
    for (p, g) in ((4, 3), (5, 2), (6, 1), (7, 2), (8, 3)):
        con += [G[0, p] == G[g, g], G[g, p] == G[p, p]]
    con += [cx == lam * cy, G[1, 2] == cx, G[1, 3] == 0]
    con += [G[4, 2] == G[3, 2], G[4, 1] == lam * G[3, 2]]
    con += [G[5, 1] == cx, G[5, 3] == G[2, 3]]
    con += [G[6, 2] == 0, G[1, 7] == 0, G[6, 7] == 0]
    con += [G[6, 3] == G[1, 8], G[6, 8] == G[1, 8]]
    con += [G[7, 3] == 0, G[2, 8] == 0, G[7, 8] == 0]
    con += [G[4, 8] == 0, G[5, 7] == 0]
    if obj == "sum": o = cp.Maximize(cx + cxp)
    pr = cp.Problem(con and o, con)
    pr.solve(solver=cp.CLARABEL)
    return pr.value, G.value

if __name__ == "__main__":
    for lam in np.linspace(0.02, 0.98, 25):
        v, G = solve(lam)
        print("lam %.3f  max(cx+cx') = %.6f (1/9 = %.6f)  cx %.4f cy %.4f cx' %.4f  t %.4f" % (lam, v, 1/9, G[1,1], G[2,2], G[3,3], G[2,3]))
