"""RESULTS.md Section 2.7: is d_max + r_v = N (strict complementarity of the theta SDP) automatic?

(A) The GHZ graphs from our searches and constructions: H33, H36, Perkel, the 14 tri-Cayley hits over Z13 and Z14
    (search/fs.log) and the affine graphs H(4,3), H(4,4), H(4,5), H(5,3).  d_max and r_v are numerical ranks of the
    interior-point optima (gaps printed); d_max + r_v = N on all of them.
(B) A counterexample: Perkel plus eight edges E' (still triangle-free and three-coloured by the contexts, so still a
    GHZ graph, with Perkel's realization optimal), against a control with eight other edges.
    * primal:  range of B_e over the optimal face for each added edge (0 = the edge is unusable), and the value
               deficit 3 - P(beta) when B_e = beta is imposed on the first added edge;
    * dual:    exact coordinates (colourings K Q K^T, K an integer basis of ker(A + 3I) = ker B_P); max lambda_min of
               Q on random s-dimensional subspaces is positive iff s <= r_v;
    * cuts:    range of Z_e + 1 over the colourings of Perkel with the other seven edges fixed at -1; an endpoint at 0
               means the new constraint only touches the colouring face.
    Expected: suspect d_max = 37, r_v = 4 (so 41 < 57); control d_max = 37, r_v = 20.

usage: python3 search/strict_complementarity.py          (about 15 minutes; numerical, not exact)
"""
import os
import re
import sys

import cvxpy as cp
import networkx as nx
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from upper_bounds import h33, h36, perkel, tri, mask_of, primal, dual_face, num_rank  # noqa: E402

TOL = dict(solver="CLARABEL", tol_feas=1e-12, tol_gap_abs=1e-12, tol_gap_rel=1e-12, max_iter=2000)
SUSPECT = [((1, 11), (2, 9)), ((0, 10), (2, 0)), ((0, 4), (1, 6)), ((0, 14), (2, 4)), ((0, 12), (2, 5)),
           ((0, 18), (2, 17)), ((1, 18), (2, 16)), ((0, 7), (2, 6))]
CONTROL = [((1, 10), (2, 15)), ((0, 4), (1, 4)), ((0, 10), (1, 10)), ((1, 7), (2, 0)), ((0, 7), (1, 11)),
           ((1, 0), (2, 16)), ((0, 13), (2, 0)), ((0, 15), (1, 0))]


def affine(q, r):
    from affine_ghz import gram
    Hn = gram(q, r)[1]
    nP, nL = q * q, r * q
    return nx.relabel_nodes(Hn, {i: ((0, i) if i < nP else ((1, i - nP) if i < nP + nL else (2, i - nP - nL)))
                                 for i in Hn})


def family():
    out = [("H33", h33()), ("H36", h36()), ("Perkel", perkel())]
    for line in open(os.path.join(HERE, "fs.log")):
        mm = re.match(r"HIT (\d+) (\(.*\)) ([\d.]+)", line)
        if mm:
            q, S = int(mm.group(1)), eval(mm.group(2))
            out.append((f"T(Z{q}; {S})", tri(q, S)))
    out += [(f"H({q},{r})", affine(q, r)) for q, r in ((4, 3), (4, 4), (4, 5), (5, 3))]
    return out


def part_a():
    print("(A) d_max + r_v on the GHZ graphs from our searches and constructions")
    for name, H in family():
        nodes = sorted(H)
        E = mask_of(H, nodes)
        th, B = primal(E)
        d, gB = num_rank(B)
        r, gZ = num_rank(dual_face(E))
        print(f"  {name:44s} N={len(nodes):3d} theta={th:.6f} d_max={d:3d} [{gB[0]:.0e}|{gB[1]:.0e}]"
              f" r_v={r:3d} [{gZ[0]:.0e}|{gZ[1]:.0e}]  d_max+r_v={d + r:3d} {'= N' if d + r == len(nodes) else '!= N'}",
              flush=True)


def part_b(EP, tag):
    P = perkel()
    nodes = sorted(P)
    n = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    A = mask_of(P, nodes).astype(int)
    H = P.copy()
    H.add_edges_from(EP)
    assert sum(nx.triangles(H).values()) == 0
    EH = mask_of(H, nodes)
    off = (~EH) & ~np.eye(n, dtype=bool)
    print(f"\n(B) Perkel + {tag}: {EP}", flush=True)
    # primal
    B = cp.Variable((n, n), symmetric=True)
    face = [B >> 0, cp.trace(B) == 1, B[off] == 0, cp.sum(B) == 3]
    rngs = []
    for u, v in EP:
        i, j = idx[u], idx[v]
        rngs.append((cp.Problem(cp.Minimize(B[i, j]), face).solve(**TOL),
                     cp.Problem(cp.Maximize(B[i, j]), face).solve(**TOL)))
    print("  primal: range of B_e over the optimal face:", " ".join(f"[{a:.0e},{b:.0e}]" for a, b in rngs),
          "(an edge of Perkel carries 5.8e-03)", flush=True)
    i0, j0 = idx[EP[0][0]], idx[EP[0][1]]
    defs = []
    for beta in (1e-4, -1e-4, 1e-3, -1e-3, 1e-2, -1e-2):
        val = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1, B[off] == 0, B[i0, j0] == beta]).solve(**TOL)
        defs.append(f"{beta:+.0e}: {3 - val:.1e}")
    print("  primal: deficit 3 - P(beta) with B_e = beta on the first added edge:", ", ".join(defs), flush=True)
    # dual, exact coordinates
    K = sp.Matrix.hstack(*sp.Matrix(A + 3 * np.eye(n, dtype=int)).nullspace())
    K = K * sp.ilcm(*[x.q for x in K])
    m = K.shape[1]
    T = np.linalg.qr(np.array(K, dtype=float))[0].T @ np.array(K, dtype=float)
    pairs = [(i, j) for i in range(m) for j in range(i, m)]
    rows, rhs = [], []
    for x in range(n):
        for y in range(x, n):
            if x == y or EH[x, y]:
                rows.append([K[x, i] * K[y, j] + (K[x, j] * K[y, i] if i != j else 0) for i, j in pairs])
                rhs.append(2 if x == y else -1)
    sol, params = sp.Matrix(rows).gauss_jordan_solve(sp.Matrix(rhs))
    f = params.shape[0]
    s0 = sol.subs({p: 0 for p in params})
    Qs = []
    for v in [s0] + [sol.subs({p: (1 if p == params[k] else 0) for p in params}) - s0 for k in range(f)]:
        Q = np.zeros((m, m))
        for (i, j), val in zip(pairs, v):
            Q[i, j] = Q[j, i] = float(val)
        Qs.append(T @ Q @ T.T)
    Qs = [Qs[0]] + [Q / np.linalg.norm(Q) for Q in Qs[1:]]
    th = cp.Variable(f)
    Qe = Qs[0] + sum(th[k] * Qs[k + 1] for k in range(f))
    r2 = np.random.default_rng(0)
    marg = {}
    for s in (2, 4, 5, 6, 10, 19, 20):
        S = np.linalg.qr(r2.normal(size=(m, s)))[0]
        t = cp.Variable()
        pr = cp.Problem(cp.Maximize(t), [S.T @ Qe @ S - t * np.eye(s) >> 0, Qe >> 0, t <= 100])
        try:                                # the feasible set has no interior when r_v < 20: first-order solver
            pr.solve(solver="SCS", eps=1e-9, max_iters=200000)
            marg[s] = f"{t.value:.0e}"
        except Exception:
            marg[s] = "solver failure"
    print(f"  dual (exact coordinates, affine dimension {f}): max lambda_min on random s-dim subspaces {marg}",
          flush=True)
    # cuts
    EP0 = mask_of(P, nodes)
    iu = np.triu_indices(n, 1)
    e = EP0[iu]
    Z = cp.Variable((n, n), symmetric=True)
    base = [Z >> 0, cp.diag(Z) == 2, Z[iu[0][e], iu[1][e]] == -1]
    cut = []
    for k, (u, v) in enumerate(EP):
        i, j = idx[u], idx[v]
        others = [Z[idx[a], idx[b]] == -1 for kk, (a, b) in enumerate(EP) if kk != k]
        cut.append((cp.Problem(cp.Minimize(Z[i, j]), base + others).solve(**TOL) + 1,
                    cp.Problem(cp.Maximize(Z[i, j]), base + others).solve(**TOL) + 1))
    print("  cuts: range of Z_e + 1 (other added edges at -1):", " ".join(f"[{a:+.0e},{b:+.0e}]" for a, b in cut),
          flush=True)


if __name__ == "__main__":
    part_a()
    part_b(SUSPECT, "E' (counterexample)")
    part_b(CONTROL, "E'' (control)")
