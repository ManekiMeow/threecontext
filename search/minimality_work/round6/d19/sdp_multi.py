"""m events x_1..x_m of one context X, vectors psi, x_i^, Pi_Y x_i^, Pi_Z x_i^ (1+3m).  Hypothesis: list of missing ordered paths
(i, W, j): no path x_i - W - W^c - x_j, i.e. <Pi_W x_i|Pi_{W^c} x_j> = 0.  Maximise sum c_i  (min total u = m - 9*max)."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp, itertools

def solve(m, miss, budget=None, obj=None):
    n = 1 + 3*m; G = cp.Variable((n, n), symmetric=True)
    X = lambda i: 1 + i; Y = lambda i: 1 + m + i; Z = lambda i: 1 + 2*m + i
    con = [G >> 0, G[0, 0] == 1]
    for i in range(m):
        c = G[X(i), X(i)]
        con += [G[0, X(i)] == c, G[0, Y(i)] == c, G[0, Z(i)] == c, G[Y(i), Z(i)] == 0]
        for j in range(m):
            if i < j: con += [G[X(i), X(j)] == 0]
            con += [G[X(i), Y(j)] == G[Y(i), Y(j)], G[X(i), Z(j)] == G[Z(i), Z(j)]]
    for (i, W, j) in miss:
        con += [G[Y(i), Z(j)] == 0] if W == "Y" else [G[Z(i), Y(j)] == 0]
    if budget is not None: con += [sum(1 - 9*G[X(i), X(i)] for i in range(m)) <= budget]
    o = sum(G[X(i), X(i)] for i in range(m)) if obj is None else obj(G, X, Y, Z)
    pr = cp.Problem(cp.Maximize(o), con); pr.solve(solver=cp.CLARABEL)
    return pr.status, pr.value, (None if G.value is None else [G.value[X(i), X(i)] for i in range(m)])

if __name__ == "__main__":
    tests = {
     "one bad pair": (2, [(0, "Y", 1)]),
     "two disjoint, same order type": (4, [(0, "Y", 1), (2, "Y", 3)]),
     "two disjoint, opposite type": (4, [(0, "Y", 1), (2, "Z", 3)]),
     "path 0-1-2 : Y,Y chain (0->1,1->2)": (3, [(0, "Y", 1), (1, "Y", 2)]),
     "star out: 0->1, 0->2 (Y)": (3, [(0, "Y", 1), (0, "Y", 2)]),
     "star in: 1->0, 2->0 (Y)": (3, [(1, "Y", 0), (2, "Y", 0)]),
     "star mixed: 0->1 Y, 0->2 Z": (3, [(0, "Y", 1), (0, "Z", 2)]),
     "triangle cyc Y": (3, [(0, "Y", 1), (1, "Y", 2), (2, "Y", 0)]),
     "triangle trans Y": (3, [(0, "Y", 1), (1, "Y", 2), (0, "Y", 2)]),
     "star out 3 leaves": (4, [(0, "Y", 1), (0, "Y", 2), (0, "Y", 3)]),
     "three disjoint": (6, [(0, "Y", 1), (2, "Y", 3), (4, "Y", 5)]),
    }
    for k, (m, miss) in tests.items():
        st, v, c = solve(m, miss)
        print("%-38s %s  min total u = %.4f   u's %s" % (k, st, m - 9*v, np.round([1 - 9*x for x in c], 3)))
