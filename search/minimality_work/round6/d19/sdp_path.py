"""Local SDP for ordered 3-paths: x, x' in X distinct; hypothesis <Pi_Y x|Pi_Z x'> = 0 (no path x-Y-Z-x').
Vectors (hat g = s g, real wlog): 0 psi, 1 x, 2 x', 3 Pi_Y x, 4 Pi_Z x, 5 Pi_Y x', 6 Pi_Z x'.  Boundary of the region of (c, c')."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp

def cons(G):
    con = [G >> 0, G[0, 0] == 1, G[1, 2] == 0]
    for i in (1, 2): con += [G[0, i] == G[i, i]]
    for (p, g) in ((3, 1), (4, 1), (5, 2), (6, 2)):
        con += [G[0, p] == G[g, g], G[g, p] == G[p, p]]
    # Pi_Y: <x|Pi_Y x'> = <Pi_Y x|x'> = <Pi_Y x|Pi_Y x'>
    con += [G[1, 5] == G[3, 2], G[3, 5] == G[3, 2]]
    con += [G[1, 6] == G[4, 2], G[4, 6] == G[4, 2]]
    con += [G[3, 4] == 0, G[5, 6] == 0]          # triangle-freeness
    return con

def boundary(th):
    G = cp.Variable((7, 7), symmetric=True)
    con = cons(G) + [G[3, 6] == 0]                # no ordered path x-Y-Z-x'
    pr = cp.Problem(cp.Maximize(np.cos(th) * G[1, 1] + np.sin(th) * G[2, 2]), con); pr.solve(solver=cp.CLARABEL)
    return pr.value, G.value

if __name__ == "__main__":
    for deg in (5, 15, 25, 30, 35, 40, 45, 50, 55, 60, 75, 85):
        th = np.radians(deg); v, G = boundary(th)
        c, cp_ = G[1, 1], G[2, 2]
        print("dir %2d  value %.6f  c %.5f c' %.5f  c+c' %.5f  u %.4f u' %.4f u+u' %.4f  other orient %.5f" % (deg, v, c, cp_, c+cp_, 1-9*c, 1-9*cp_, 2-9*(c+cp_), G[5, 4]))
