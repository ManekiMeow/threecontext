# round9/h8k: cross_x formula and the second row of (C) on the rlz.py rank-one cases
# (header reused from round8/verify-h8close/ref_rlz.py)
# Referee's own checks of the event identities used by h8close on the rlz.py test realizations
# (base, extra, split and degenerate), rank-one 10-contexts A with eight common trine planes.
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, degenerate, fix_phases
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, sv, vh = np.linalg.svd(M, full_matrices=False); return u[:, sv > tol]
Rs = base_realizations() + extra_realizations() + split_realizations()
# degenerate ones: split an event of a 11/12-context and add a zero-probability direction elsewhere
extra = []
for R in Rs[:4]:
    for k in range(3):
        for k2 in range(3):
            if k2 == k: continue
            try: extra.append(degenerate(R, R.I[k][0], k2))
            except Exception as e: pass
Rs = Rs + extra
ncase = 0; nreal = 0


for R in Rs:
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    c = R.c.real; s = np.sqrt(np.maximum(c, 0)); uu = 1 - 9 * c; psi = R.psi; E = R.E
    for k in range(3):
        A = list(R.I[k])
        if len(A) != 10 or c[A].min() < 1e-12: continue
        VA = R.V[:, A]
        sv = np.linalg.svd(E @ VA, compute_uv=False)
        if (sv > 1e-8).sum() != 1: continue
        _, _, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj(); l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
        h = E @ l; lam = l.conj() @ VA; sA = s[A]
        for X in [j for j in range(3) if j != k]:
            Y = list(R.I[X]); ncase += 1
            PX = R.Pi[X]; phi = (2 * PX @ h).conj() @ R.V[:, Y]; P = l.conj() @ R.V[:, Y]
            NB = adj[np.ix_(A, Y)]
            for j in range(len(Y)):
                Na = NB[:, j]; n = Na.sum(); U = uu[np.array(A)[Na]].sum(); cx = c[Y[j]]; sx = s[Y[j]]
                Rx = (sA[Na] * lam[Na]).sum(); dl = n - 3 - U
                rec("second row of (C): <l|g_x> - (3 s_x R_x + U_x phi_x)", abs(P[j] - (3 * sx * Rx + U * phi[j])))
                cr = 4 * (np.conj(P[j]) * (phi[j] - P[j])).real
                f = 4 * U * (1 - U) * abs(phi[j]) ** 2 - 4 * cx * dl * (1 - 2 * U) - 36 * cx * abs(Rx) ** 2
                rec("[info] |cross_x| itself", abs(cr)); rec("cross_x: 4Re(conj(P)(phi-P)) - [4U(1-U)Phi^2 - 4c delta(1-2U) - 36c|R|^2]", abs(cr - f))
print("(A,X) cases", ncase)
for kk, v in W.items(): print("  %-80s max %.2e (%d)" % (kk, v[0], v[1]))
