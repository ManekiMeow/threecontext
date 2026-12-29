"""Local SDP, cross version: x in X, y in Y NON-adjacent; hypothesis <Pi_Y x|Pi_Z y> = 0 (no path x - y' - z - y).
Vectors: 0 psi, 1 x, 2 y, 3 Pi_Y x, 4 Pi_Z x, 5 Pi_X y, 6 Pi_Z y (hat g = s g)."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp

def cons(G, adj=False):
    con = [G >> 0, G[0, 0] == 1]
    for i in (1, 2): con += [G[0, i] == G[i, i]]
    for (p, g) in ((3, 1), (4, 1), (5, 2), (6, 2)):
        con += [G[0, p] == G[g, g], G[g, p] == G[p, p]]
    con += [G[3, 4] == 0, G[5, 6] == 0]
    # y in S_Y: <Pi_Y x|y> = <x|y>; x in S_X: <Pi_X y|x> = <x|y>
    con += [G[3, 2] == G[1, 2], G[5, 1] == G[1, 2]]
    # Pi_Z x, Pi_Z y
    con += [G[4, 2] == G[1, 6], G[4, 6] == G[1, 6]]
    if adj: con += [G[1, 6] == 0]
    else: con += [G[1, 2] == 0]
    return con

def boundary(th, which, adj=False):
    G = cp.Variable((7, 7), symmetric=True)
    con = cons(G, adj)
    if which == "xYZy": con += [G[3, 6] == 0]
    if which == "xZXy": con += [G[4, 5] == 0]
    if which == "xZy": con += [G[1, 6] == 0]
    pr = cp.Problem(cp.Maximize(np.cos(th) * G[1, 1] + np.sin(th) * G[2, 2]), con); pr.solve(solver=cp.CLARABEL)
    return pr.value, G.value

if __name__ == "__main__":
    for adj in (False, True):
        for which in ("xYZy", "xZXy", "xZy"):
            if adj and which == "xZy": continue
            print("adjacent" if adj else "non-adjacent", "missing path", which)
            for deg in (5, 20, 35, 45, 55, 70, 85):
                th = np.radians(deg); v, G = boundary(th, which, adj)
                c, cp_ = G[1, 1], G[2, 2]
                print("  dir %2d  c_x %.5f c_y %.5f  sum %.5f  u_x %.4f u_y %.4f sum u %.4f" % (deg, c, cp_, c+cp_, 1-9*c, 1-9*cp_, 2-9*(c+cp_)))
