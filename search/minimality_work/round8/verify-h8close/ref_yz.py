# Referee's own implementation of the YZ-CALC identities on the rlz.py test realizations (rank-one 10-contexts with
# eight common trine planes; Y, Z the other two contexts, any sizes; tails in general dimension).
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
for R in Rs[:4]:
    for k in range(3):
        for k2 in range(3):
            if k2 != k:
                try: Rs.append(degenerate(R, R.I[k][0], k2))
                except Exception: pass
nc = 0
for R in Rs:
    R = fix_phases(R); V = R.V; G = V.conj().T @ V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    c = R.c.real; s = np.sqrt(np.maximum(c, 0)); psi = R.psi; E = R.E; D = R.D; P = np.outer(psi, psi.conj())
    for k in range(3):
        A = list(R.I[k])
        if len(A) != 10 or c[A].min() < 1e-12: continue
        VA = V[:, A]
        if (np.linalg.svd(E @ VA, compute_uv=False) > 1e-8).sum() != 1: continue
        _, _, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj(); l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
        o = [j for j in range(3) if j != k]; Yc, Zc = o
        Ap = orth(VA - np.outer(psi, psi.conj() @ VA)); Usp = orth(Ap - np.outer(l, l.conj() @ Ap))
        pU = (R.Pi[Yc] - R.Pi[Zc]) @ Usp
        if Usp.shape[1] - np.linalg.matrix_rank(R.Pi[k] @ pU, tol=1e-8) != 8: continue
        T = orth(np.column_stack([Usp, pU])); PR = np.eye(D) - P - T @ T.conj().T
        YR = orth(PR @ R.Pi[Yc] @ PR); ZR = orth(PR @ R.Pi[Zc] @ PR)
        Y, Z = list(R.I[Yc]), list(R.I[Zc]); nc += 1
        tY = YR.conj().T @ V[:, Y]; tZ = ZR.conj().T @ V[:, Z]; sY, sZ = s[Y], s[Z]
        C = YR.conj().T @ ZR; LY = YR.conj().T @ l; LZ = ZR.conj().T @ l
        Gam = C + 2 * np.outer(LY, LZ.conj()); Gp = C - 2 * np.outer(LY, LZ.conj()); H = C @ C.conj().T
        GYZ = G[np.ix_(Y, Z)]; K = V[:, Y].conj().T @ R.Pi[k] @ V[:, Z]; N = adj[np.ix_(Y, Z)]
        M = 3 * np.outer(sY, sZ) + tY.conj().T @ Gam @ tZ
        rec("YZM", abs(GYZ + 2 * K - M).max()); rec("G o K", abs(GYZ * K).max())
        Nm = GYZ - 2 * K; rec("YZSIGN", abs(Nm @ Nm.conj().T - np.eye(len(Y)) + tY.conj().T @ (np.eye(YR.shape[1]) - Gp @ Gp.conj().T) @ tY).max())
        for i in range(len(Y)):
            Nz = N[i]; ty = tY[:, i]
            rec("YZR first", abs((GYZ[i, Nz] * sZ[Nz]).sum() - sY[i]))
            rec("YZR tail", abs(GYZ[i, Nz] @ tZ[:, Nz].conj().T - ty.conj() @ C).max())
            if c[Y[i]] > 1e-12:
                PN = tZ[:, Nz] @ tZ[:, Nz].conj().T
                rec("YZDEG", abs(c[Z][Nz].sum() - (1/3 - ty.conj() @ Gam @ (C - Gam @ PN).conj().T @ ty / (9 * c[Y[i]]))))
            for j in range(len(Y)):
                if j == i: continue
                t2 = tY[:, j]; Cc = Nz & N[j]
                rec("YZT2", abs((GYZ[i, Cc] * GYZ[j, Cc].conj()).sum() - (0.75 * sY[i] * sY[j] + ty.conj() @ (H - np.eye(len(ty)) / 4) @ t2)))
                Dl = Nz ^ N[j]
                rec("YZSA", abs((M[i, Dl] * M[j, Dl].conj()).sum() - 0.5 * (9 * sY[i] * sY[j] + ty.conj() @ (Gam @ Gam.conj().T + np.eye(len(ty)) - Gp @ Gp.conj().T) @ t2)))
                one = Nz & ~N[j]
                rec("YZ3P", abs((GYZ[i, one] * np.conj(2 * K[j, one])).sum() - (2.25 * sY[i] * sY[j] + 0.25 * ty.conj() @ t2 + 2 * ty.conj() @ C @ np.outer(LZ, LY.conj()) @ t2)))
                if not Cc.any(): rec("TC-i: ss' - |t||t'| (<=0)", sY[i] * sY[j] - np.linalg.norm(ty) * np.linalg.norm(t2))
                if not one.any(): rec("TC-ii: 3ss' - |t||t'| (<=0)", 3 * sY[i] * sY[j] - np.linalg.norm(ty) * np.linalg.norm(t2))
print("cases", nc)
for kk, v in W.items(): print("  %-34s max %.2e (%d)" % (kk, v[0], v[1]))
