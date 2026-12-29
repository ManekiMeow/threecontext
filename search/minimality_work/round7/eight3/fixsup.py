"""GUIDANCE ONLY: refine a pair-level point with its support FROZEN (S = {|G| > |K|}): smooth residual
r = (K on S, G off S), LM on O(10) x O(11) (Cayley steps, as in round6 connect8/pair_probe.py), nu and kappa^2 free or fixed.
Usage: python3 fixsup.py file.npy [free|fixnu]   (file: OA(100), OZ(121), nu, k2 as saved by nearmiss.py)"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
na, nz = 10, 11
def mats(nu, kap):
    C = np.zeros((na, nz)); K = np.zeros((na, nz)); C[0, 0] = 1; K[0, 0] = 1
    for j in range(1, 9): C[j, j] = -.5; K[j, j] = .25
    C[9, 9] = np.sqrt(max(nu, 0)); K[9, 10] = kap / 2
    return C, K
z = np.load(sys.argv[1]); mode = sys.argv[2] if len(sys.argv) > 2 else "free"
OA = z[:100].reshape(10, 10); OZ = z[100:221].reshape(11, 11); nu, k2 = float(z[221]), float(z[222])
C, K = mats(nu, np.sqrt(k2)); G = OA.T @ C @ OZ; Kk = OA.T @ K @ OZ; S = np.abs(G) > np.abs(Kk)
def res(OA, OZ, nu, k2):
    C, K = mats(nu, np.sqrt(max(k2, 0))); G = OA.T @ C @ OZ; Kk = OA.T @ K @ OZ
    return G, Kk, np.where(S, Kk, G).ravel()
iuA = np.triu_indices(na, 1); iuZ = np.triu_indices(nz, 1); nA = len(iuA[0]); nZ = len(iuZ[0])
G, Kk, r = res(OA, OZ, nu, k2); f = r @ r; mu = 1e-3
print("start: nu %.4f k2 %.4f  frozen-support residual %.3e  (edges %d)" % (nu, k2, f, S.sum()))
for it in range(400):
    J = np.zeros((na * nz, nA + nZ + 2))
    for t, (i, j) in enumerate(zip(*iuA)):
        dG = np.zeros((na, nz)); dK = np.zeros((na, nz)); dG[i] = -G[j]; dG[j] = G[i]; dK[i] = -Kk[j]; dK[j] = Kk[i]
        J[:, t] = np.where(S, dK, dG).ravel()
    for t, (i, j) in enumerate(zip(*iuZ)):
        dG = np.zeros((na, nz)); dK = np.zeros((na, nz)); dG[:, j] = G[:, i]; dG[:, i] = -G[:, j]; dK[:, j] = Kk[:, i]; dK[:, i] = -Kk[:, j]
        J[:, nA + t] = np.where(S, dK, dG).ravel()
    if mode == "free":
        e = 1e-7
        _, _, rp = res(OA, OZ, min(nu + e, 1), k2); _, _, rm = res(OA, OZ, nu - e, k2); J[:, -2] = (rp - rm) / (min(nu + e, 1) - nu + e)
        _, _, rp = res(OA, OZ, nu, k2 + e); _, _, rm = res(OA, OZ, nu, max(k2 - e, 0)); J[:, -1] = (rp - rm) / (e + min(e, k2))
    H = J.T @ J; g = J.T @ r; ok = False
    for _ in range(10):
        st = -np.linalg.solve(H + mu * np.eye(H.shape[0]), g)
        Sa = np.zeros((na, na)); Sa[iuA] = st[:nA]; Sa -= Sa.T; Tz = np.zeros((nz, nz)); Tz[iuZ] = st[nA:nA + nZ]; Tz -= Tz.T
        QA = OA @ np.linalg.solve(np.eye(na) - Sa / 2, np.eye(na) + Sa / 2); QZ = OZ @ np.linalg.solve(np.eye(nz) - Tz / 2, np.eye(nz) + Tz / 2)
        nu1 = min(max(nu + st[-2], 0), 1) if mode == "free" else nu; k1 = min(max(k2 + st[-1], 0), 1 - nu1) if mode == "free" else k2
        G1, K1, r1 = res(QA, QZ, nu1, k1); f1 = r1 @ r1
        if f1 < f: ok = True; break
        mu *= 4
    if not ok: break
    OA, OZ, nu, k2, G, Kk, r, f = QA, QZ, nu1, k1, G1, K1, r1, f1; mu = max(mu / 5, 1e-12)
    if f < 1e-26: break
sA = OA[0]; sZ = OZ[0]
print("end:   nu %.6f k2 %.3e  frozen-support residual %.3e after %d its; min|G| on S %.3e, min|s_A| %.3e, min|s_X| %.3e"
      % (nu, k2, f, it, np.abs(G[S]).min(), np.abs(sA).min(), np.abs(sZ).min()))
np.save("fixsup_out.npy", np.concatenate([OA.ravel(), OZ.ravel(), [nu, k2]]))
