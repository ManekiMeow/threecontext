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
    c = R.c.real; s = np.sqrt(np.maximum(c, 0)); uu = 1 - 9 * c; psi = R.psi; E = R.E; D = R.D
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
        Ap = orth(VA - np.outer(psi, psi.conj() @ VA)); Usp = orth(Ap - np.outer(l, l.conj() @ Ap))
        pU = (R.Pi[others[0]] - R.Pi[others[1]]) @ Usp
        nt = Usp.shape[1] - np.linalg.matrix_rank(R.Pi[k] @ pU, tol=1e-8)
        if nt != 8: continue
        rig = [i for i in range(10) if uu[A[i]] < 1e-12]
        for X in others:
            Y = list(R.I[X]); ncase += 1; used = True
            PX = R.Pi[X]; nu = np.linalg.norm(PX @ l) ** 2; phi = (2 * PX @ h).conj() @ R.V[:, Y]
            sY = s[Y]; cY = c[Y]; uY = uu[Y]; NB = adj[np.ix_(A, Y)]
            Xc = others[0] if X == others[1] else others[1]
            wv = 2 * PX @ R.Pi[Xc] @ l; chi = np.linalg.norm(wv)
            for j in range(len(Y)):
                Na = NB[:, j]; n = Na.sum(); U = uu[np.array(A)[Na]].sum()
                # 3.101(a) multiplied by s_x
                rec("3.101(a): sum c_a(3 s_x + r_a conj phi_x) - s_x", abs((cA[Na] * (3 * sY[j] + rA[Na] * np.conj(phi[j]))).sum() - sY[j]))
                rec("3.101(a): |phi|^2 - u_x (<= 0)", abs(phi[j]) ** 2 - uY[j])
                Rx = (sA[Na] * lam[Na]).sum()
                rec("COL-CS: R_x conj(phi_x) - s_x(3 - n + U)/3", abs(Rx * np.conj(phi[j]) - sY[j] * (3 - n + U) / 3))
                rec("COL-CS: c_x (3-n+U)^2 - |phi_x|^2 (n-U)U (<= 0)", cY[j] * (3 - n + U) ** 2 - abs(phi[j]) ** 2 * (n - U) * U)
                if cY[j] > 1e-12:
                    rec("COL-CS: (3-n+U)^2 - rho_x(n-U)U (<= 0)", (3 - n + U) ** 2 - 9 * uY[j] / (1 - uY[j]) * (n - U) * U)
                    if n == 3: rec("COL-CS n=3: U - 27u/(1+8u) (<= 0)", U - 27 * uY[j] / (1 + 8 * uY[j]))
                if chi > 1e-9 and chi <= 0.5 and cY[j] > 1e-12:
                    th = chi * (np.sqrt(nu) / 2 + chi) / (1 + 2 * np.sqrt(nu) * chi)
                    rec("[info, needs |X|=11] COLB first form - theta u", cY[j] * (n - 3 - U) + (1 - U) * abs(phi[j]) ** 2 - th * uY[j])
                # column identity with w = 2 Pi_X Pi_Xc l
                bx = (wv.conj() @ R.V[:, Y[j]])
                rec("column identity c(n-3-U)+(1-U)|phi|^2 - conj(phi)<w|g_x>", abs(cY[j] * (n - 3 - U) + (1 - U) * abs(phi[j]) ** 2 - np.conj(phi[j]) * bx))
            for i in range(10):
                Nx = NB[i]; m = cY[Nx].sum(); Q = (abs(phi[Nx]) ** 2).sum(); F = (sY[Nx] * np.conj(phi[Nx])).sum()
                rec("(R) first: 3m + r_a F - 1", abs(3 * m + rA[i] * F - 1))
                rec("(R) second: F - (nu - Q) conj(r_a)/3", abs(F - (nu - Q) * np.conj(rA[i]) / 3))
                rho = uu[A[i]] / cA[i]; kap = (nu - Q) * rho
                rec("H8-DEG2: m - (3 - kappa)/9", abs(m - (3 - kap) / 9))
                rec("H8-DEG2: nu kappa - 3Q (<= 0)", nu * kap - 3 * Q)
                if Nx.sum() == 2: rec("H8-DEG2: |N|=2: 3 - nu(2-nu)rho (<= 0)", 3 - nu * (2 - nu) * rho)
                for i2 in rig:
                    if i2 == i: continue
                    Cc = Nx & NB[i2]
                    rec("(T2R): sum_{C} c_x(3 + conj(r_a) f_x) - 1/4 (s-multiplied)", abs((cY[Cc] * 3 + np.conj(rA[i]) * sY[Cc] * phi[Cc]).sum() - 0.25))
            # Theorem 3.1 step 2 and K2-X0COL(i)-type sum for rigid pairs
            for i1 in rig:
                for i2 in rig:
                    if i2 <= i1: continue
                    Cc = NB[i1] & NB[i2]
                    rec("Thm3.1: rigid pair common mass - 1/12", abs(cY[Cc].sum() - 1 / 12))
    nreal += used
    if used: print("used:", R.name)
print("realizations used", nreal, "of", len(Rs), "; (A,X) cases", ncase)
for kk, v in W.items(): print("  %-72s max %.2e (%d)" % (kk, v[0], v[1]))
