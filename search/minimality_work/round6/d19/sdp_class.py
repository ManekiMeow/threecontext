"""Class SDP: x, x' in X; Y- and Z-events are classed by adjacency (10: only x, 01: only x', 11: both, 00: none).
Vectors: psi, x^, x'^, and for each class K the projections P_K psi, P_K x^ (if ~x), P_K x'^ (if ~x').
Orthogonality of Y-class K and Z-class L whenever they share x or x' (triangle-freeness), plus the hypothesis:
no path x-Y-Z-x': Y10,Y11 perp Z01,Z11.  Option sub: N_Y(x) subset N_Y(x') (Y10 empty).  Option deg1: Y10 empty, Y11 = {y}."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp, itertools, sys

def model(hyp="YZ", drop=()):
    names = [("psi",), ("x",), ("xp",)]
    cl = {}
    for W in "YZ":
        for K in ("10", "01", "11"):
            if (W, K) in drop: continue
            cl[(W, K)] = {}
            for v in ("psi", "x", "xp"):
                if v == "x" and K[0] == "0": continue
                if v == "xp" and K[1] == "0": continue
                cl[(W, K)][v] = len(names); names.append((W, K, v))
    n = len(names); G = cp.Variable((n, n), symmetric=True)
    base = {"psi": 0, "x": 1, "xp": 2}
    con = [G >> 0, G[0, 0] == 1, G[0, 1] == G[1, 1], G[0, 2] == G[2, 2], G[1, 2] == 0]
    for key, d in cl.items():
        for v, i in d.items():
            for u in ("psi", "x", "xp"):
                if u in d: con += [G[base[u], i] == G[d[u], i]]
                else: con += [G[base[u], i] == 0]
    # psi in S_Y, S_Z : sum over classes ~x of <psi|P_K x> = c_x
    for W in "YZ":
        for v, c in (("x", G[1, 1]), ("xp", G[2, 2])):
            con += [sum(G[0, d[v]] for key, d in cl.items() if key[0] == W and v in d) == c]
    keys = list(cl)
    for k1, k2 in itertools.combinations(keys, 2):
        orth = False
        if k1[0] == k2[0]: orth = True
        else:
            Yk, Zk = (k1, k2) if k1[0] == "Y" else (k2, k1)
            if (Yk[1][0] == "1" and Zk[1][0] == "1") or (Yk[1][1] == "1" and Zk[1][1] == "1"): orth = True
            if "YZ" in hyp and Yk[1][0] == "1" and Zk[1][1] == "1": orth = True      # no x-Y-Z-x'
            if "ZY" in hyp and Zk[1][0] == "1" and Yk[1][1] == "1": orth = True      # no x-Z-Y-x'
        if orth:
            for i in cl[k1].values():
                for j in cl[k2].values(): con += [G[i, j] == 0]
    # <P_K x|P_K x'> consistency is automatic (same entry); common masses >= 0 automatic (norms)
    return G, con, cl, names

if __name__ == "__main__":
    for label, hyp, drop in (("one order missing", "YZ", ()), ("both orders missing", "YZ,ZY", ()),
                             ("N_Y(x) in N_Y(x')", "YZ", (("Y", "10"),)),
                             ("no hypothesis (control)", "", ())):
        for th in (45, 20, 70):
            G, con, cl, names = model(hyp, drop); t = np.radians(th)
            pr = cp.Problem(cp.Maximize(np.cos(t)*G[1, 1] + np.sin(t)*G[2, 2]), con); pr.solve(solver=cp.CLARABEL)
            c, cp_ = G.value[1, 1], G.value[2, 2]
            print("%-26s dir %2d  c %.5f c' %.5f  sum %.6f  u %.4f u' %.4f  u+u' %.4f  (%s)" % (label, th, c, cp_, c+cp_, 1-9*c, 1-9*cp_, 2-9*(c+cp_), pr.status))
