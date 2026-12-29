"""own SDP: largest p_c for an event c in C whose complete list in A is {1,2,3}. Vectors: psi, f_1..f_3,
f_c, cells of B and of C-{c} by nonempty trace on {1,2,3}. Relations: same context orthogonal, no triangle."""
import cvxpy as cp, itertools
masks = range(1, 8)
V = [("s",)]+[("A", 1 << i) for i in range(3)]+[("R", 7)]+[("B", m) for m in masks]+[("C", m) for m in masks]
n = len(V); X = cp.Variable((n, n), symmetric=True); cons = [X >> 0, X[0, 0] == 1]
idx = {v: i for i, v in enumerate(V)}
for v in V[1:]: cons.append(X[0, idx[v]] == X[idx[v], idx[v]])
def ctxt(v): return {"A": 0, "B": 1, "R": 2, "C": 2}[v[0]]
for v, w in itertools.combinations(V[1:], 2):
    zero = ctxt(v) == ctxt(w)
    if not zero:
        if "A" in (v[0], w[0]): zero = not v[1] & w[1]            # not adjacent to the marked column
        else: zero = bool(v[1] & w[1])                               # common neighbour in A -> orthogonal
    if zero: cons.append(X[idx[v], idx[w]] == 0)
for i in range(3):
    a = ("A", 1 << i)
    cons.append(sum(X[idx[a], idx[("B", m)]] for m in masks) == X[idx[a], idx[a]])
    cons.append(sum(X[idx[a], idx[("C", m)]] for m in masks)+X[idx[a], idx[("R", 7)]] == X[idx[a], idx[a]])
c = idx[("R", 7)]
cons.append(sum(X[c, idx[("A", 1 << i)]] for i in range(3)) == X[c, c])
pr = cp.Problem(cp.Maximize(X[c, c]), cons); pr.solve(solver=cp.CLARABEL)
print("max p_c =", pr.value, " 71/640 =", 71/640, "10p <=", 10*pr.value)
