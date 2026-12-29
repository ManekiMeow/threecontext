# round9/h8k: K1-SPLIT and K1-DREQ on the rlz.py test realizations (built from round8/verify-h8close/ref_rlz.py)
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
    used = False
    for k in range(3):
        A = list(R.I[k])
        if len(A) != 10 or c[A].min() < 1e-12: continue
        VA = R.V[:, A]
        sv = np.linalg.svd(E @ VA, compute_uv=False)
        if (sv > 1e-8).sum() != 1: continue
        _, _, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj(); l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
        h = E @ l; lam = l.conj() @ VA; sA = s[A]; rA = lam / sA; cA = c[A]
        others = [j for j in range(3) if j != k]
        rig = [i for i in range(10) if uu[A[i]] < 1e-12]
        for X in others:
            Y = list(R.I[X]); ncase += 1; used = True
            PX = R.Pi[X]; phi = (2 * PX @ h).conj() @ R.V[:, Y]
            sY = s[Y]; cY = c[Y]; NB = adj[np.ix_(A, Y)]
            for i in range(10):
                Nx = NB[i]
                rec("row sum: sum_N c_x(3 + conj(r_a) f_x) - 1 (s-mult.)", abs((3 * cY[Nx] + np.conj(rA[i]) * sY[Nx] * phi[Nx]).sum() - 1))
                for i1 in rig:
                    if i1 == i: continue
                    D0 = Nx & ~NB[i1]; d = int(D0.sum())
                    rec("K1-SPLIT: sum_{N(a) minus N(a1)} c_x(3 + conj(r_a) f_x) - 3/4", abs((3 * cY[D0] + np.conj(rA[i]) * sY[D0] * phi[D0]).sum() - 0.75))
                    rec("K1-SPLIT: d_a >= 1 violated", float(d < 1))
                    rho = uu[A[i]] / cA[i]
                    if d == 1: rec("K1-DREQ: d=1 => rho_a >= 45/4: 45/4 - rho (<= 0)", 45 / 4 - rho)
                    if d == 2: rec("K1-DREQ: d=2 => rho_a >= 9/16: 9/16 - rho (<= 0)", 9 / 16 - rho)
                    rec("[info] d_a = |N(a) minus N(a1)| = %d" % d, 0.0)
    nreal += used
    if used: print("used:", R.name)
print("realizations used", nreal, "of", len(Rs), "; (A,X) cases", ncase)
for kk, v in W.items(): print("  %-72s max %.2e (%d)" % (kk, v[0], v[1]))
