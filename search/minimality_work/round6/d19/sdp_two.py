"""Cost (min total u) of pairs x, x' in X without a common Y-neighbour: <Pi_Y x^|Pi_Y x'^> = 0 (1+3m vectors, Clarabel); guidance only."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp, itertools
def solve(m, E, both=()):
    n = 1 + 3*m; G = cp.Variable((n, n), symmetric=True)
    X = lambda i: 1 + i; Y = lambda i: 1 + m + i; Z = lambda i: 1 + 2*m + i
    con = [G >> 0, G[0, 0] == 1]
    for i in range(m):
        c = G[X(i), X(i)]
        con += [G[0, X(i)] == c, G[0, Y(i)] == c, G[0, Z(i)] == c, G[Y(i), Z(i)] == 0]
        for j in range(m):
            if i < j: con += [G[X(i), X(j)] == 0]
            con += [G[X(i), Y(j)] == G[Y(i), Y(j)], G[X(i), Z(j)] == G[Z(i), Z(j)]]
    for (i, j) in E: con += [G[Y(i), Y(j)] == 0]
    for (i, j) in both: con += [G[Y(i), Y(j)] == 0, G[Z(i), Z(j)] == 0]
    pr = cp.Problem(cp.Maximize(sum(G[X(i), X(i)] for i in range(m))), con); pr.solve(solver=cp.CLARABEL)
    return pr.status, m - 9*pr.value, [1 - 9*G.value[X(i), X(i)] for i in range(m)]
K = lambda S: list(itertools.combinations(S, 2))
tests = {"pair": (2, [(0, 1)]), "2-star": (3, [(0, 1), (0, 2)]), "3-star": (4, [(0, i) for i in (1, 2, 3)]), "triangle": (3, K(range(3))),
 "2 disjoint": (4, [(0, 1), (2, 3)]), "4 disjoint": (8, [(0, 1), (2, 3), (4, 5), (6, 7)]), "C4": (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
 "K4": (4, K(range(4))), "K5": (5, K(range(5))), "P4": (4, [(0, 1), (1, 2), (2, 3)]), "C5": (5, [(i, (i+1) % 5) for i in range(5)])}
for k, (m, E) in tests.items():
    st, v, u = solve(m, E); print("%-11s %s min total u %.4f %s" % (k, st, v, np.round(u, 3)), flush=True)
st, v, u = solve(2, [], [(0, 1)]); print("pair without common neighbour in Y and Z: %.4f" % v)
