"""Referee: counterexample hunt for R6-ORD / GOOD8 on subspace models.  Solve the SDP with the relations of v_cert.py (independent generator), turn the optimal Gram
matrix into actual vectors psi, x_i and subspaces S_Y = span(psi, Pi_Y x_i), S_Z = span(psi, Pi_Z x_i), and check on the model: Pi_Y x_i, Pi_Z x_i are the
intended projections, <x_i|Pi_Y Pi_Z|x_i> = 0, arcs vanish.  So the optimum is attained by a genuine subspace model and must lie below mu (never above)."""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, cvxpy as cp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v_cert import relations_multi, CASES
extra = {"in-star": (3, [(0, 1), (2, 1)], 4/15), "two disjoint": (4, [(0, 1), (2, 3)], 16/45), "K4 cyc+sink": (4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)], 1/3),
         "both orders": (2, [(0, 1), (1, 0)], 1/9), "3-star out": (4, [(0, 1), (0, 2), (0, 3)], None), "C4 cyc": (4, [(0, 1), (1, 2), (2, 3), (3, 0)], None)}
for name, (m, arcs, mu) in list(CASES.items()) + list(extra.items()):
    lab = ['psi'] + [('x', i) for i in range(m)] + [('Y', i) for i in range(m)] + [('Z', i) for i in range(m)]; ix = {l: k for k, l in enumerate(lab)}; n = len(lab)
    G = cp.Variable((n, n), symmetric=True); con = [G >> 0, G[0, 0] == 1]
    for nm, A in relations_multi(m, arcs): con.append(sum(v*G[ix[a], ix[b]] for (a, b), v in A.items()) == 0)
    pr = cp.Problem(cp.Maximize(sum(G[1+i, 1+i] for i in range(m))), con); pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    w, U = np.linalg.eigh(G.value); V = (U*np.sqrt(np.clip(w, 0, None))).T             # columns = vectors
    psi = V[:, 0]; X = V[:, 1:1+m]; Yv = V[:, 1+m:1+2*m]; Zv = V[:, 1+2*m:]
    def proj(M):
        q, s, _ = np.linalg.svd(M, full_matrices=False); q = q[:, s > 1e-4]; return q @ q.T
    PY, PZ = proj(np.column_stack([psi, Yv])), proj(np.column_stack([psi, Zv])); cs = (psi @ X)**2/np.sum(X**2, axis=0)
    e1 = max(np.abs(PY @ X - Yv).max(), np.abs(PZ @ X - Zv).max()); e2 = max(abs(X[:, i] @ PY @ PZ @ X[:, i]) for i in range(m)); e3 = max(abs(X[:, i] @ PY @ PZ @ X[:, j]) for i, j in arcs)
    e4 = np.abs(X.T @ X - np.diag(np.diag(X.T @ X))).max()
    print("%-17s max sum c = %.6f  min total u = %.4f  %s | model: sum c = %.6f, projections %.0e, triangle terms %.0e, arcs %.0e, orthogonality %.0e, max c %.4f"
          % (name, pr.value, m - 9*pr.value, "" if mu is None else "claimed bound sum c < %.6f" % float(mu), cs.sum(), e1, e2, e3, e4, cs.max()))
