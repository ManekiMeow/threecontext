"""GUIDANCE ONLY (no proof): does the PAIR-LEVEL problem of the eight-plane case have solutions with 11 positive events?
Pair-level data (A 10 events, Z 11 events, third context eliminated): in the coordinates
  S_A = (psi, u_1..u_8, l),  S_Z = (psi, v_1..v_8, zh1, zh2)
  C  = <x|y>        = diag(1, -1/2 x8, [sqrt(nu), 0]),
  Km = <x|Pi_Y|y>   = diag(1,  1/4 x8, [0, kappa/2]),   (C + 2 Km = diag(3, 0 x8, [sqrt nu, kappa]) has rank 2)
find orthonormal bases O_A, O_Z with G o K = 0 entrywise, G = O_A^* C O_Z, K = O_A^* Km O_Z.
Least squares (Levenberg-Marquardt on the orthogonal groups, real case) from random starts; supports are never enumerated.
Run: OMP_NUM_THREADS=1 python3 pair_probe.py [nz] [seconds] [seed] [fixed nu,kappa2 | free]"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import expm

nz = int(sys.argv[1]) if len(sys.argv) > 1 else 11
secs = float(sys.argv[2]) if len(sys.argv) > 2 else 60
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
mode = sys.argv[4] if len(sys.argv) > 4 else "free"
rng = np.random.default_rng(seed)
na = 10; tz = nz - 9            # dimension of the Z-tail (2 for |Z| = 11; 3 for |Z| = 12, extra sector directions)

def mats(nu, kap):
    C = np.zeros((na, nz)); K = np.zeros((na, nz))
    C[0, 0] = 1; K[0, 0] = 1
    for j in range(1, 9): C[j, j] = -0.5; K[j, j] = 0.25
    C[9, 9] = np.sqrt(nu);
    if nz >= 11: K[9, 10] = kap / 2
    return C, K

iuA = np.triu_indices(na, 1); iuZ = np.triu_indices(nz, 1)
def solve(nu, k2, iters=150):
    OA = np.linalg.qr(rng.normal(size=(na, na)))[0]; OZ = np.linalg.qr(rng.normal(size=(nz, nz)))[0]
    free = mode == "free"
    mu = 1e-2; last = np.inf
    def res(OA, OZ, nu, k2):
        C, K = mats(nu, np.sqrt(k2)); G = OA.T @ C @ OZ; Kk = OA.T @ K @ OZ
        return G, Kk, (G * Kk).ravel()
    G, Kk, r = res(OA, OZ, nu, k2); f = r @ r
    for it in range(iters):
        # OA -> OA exp(S), OZ -> OZ exp(T): dG = -S G + G T (S,T skew)
        nA = len(iuA[0]); nZ = len(iuZ[0]); J = np.zeros((na * nz, nA + nZ + 2))
        for t, (i, j) in enumerate(zip(*iuA)):
            dG = np.zeros((na, nz)); dK = np.zeros((na, nz))
            # S = E_ij - E_ji ; -S G : row i -> -G_j, row j -> +G_i
            dG[i] = -G[j]; dG[j] = G[i]; dK[i] = -Kk[j]; dK[j] = Kk[i]
            J[:, t] = (dG * Kk + G * dK).ravel()
        for t, (i, j) in enumerate(zip(*iuZ)):
            dG = np.zeros((na, nz)); dK = np.zeros((na, nz))
            # G T : column j -> +G_i, column i -> -G_j
            dG[:, j] = G[:, i]; dG[:, i] = -G[:, j]; dK[:, j] = Kk[:, i]; dK[:, i] = -Kk[:, j]
            J[:, nA + t] = (dG * Kk + G * dK).ravel()
        if free:
            e = 1e-6
            C1, K1 = mats(nu + e, np.sqrt(k2)); C0, K0 = mats(nu - e if nu > e else nu, np.sqrt(k2))
            dG = OA.T @ (C1 - C0) @ OZ / (2 * e if nu > e else e); J[:, -2] = (dG * Kk).ravel()
            _, K1 = mats(nu, np.sqrt(k2 + e)); _, K0 = mats(nu, np.sqrt(max(k2 - e, 0)))
            dK = OA.T @ (K1 - K0) @ OZ / (e + min(e, k2)); J[:, -1] = (G * dK).ravel()
        H = J.T @ J; g = J.T @ r
        ok = False
        for _ in range(8):
            step = -np.linalg.solve(H + mu * np.eye(H.shape[0]), g)
            S = np.zeros((na, na)); S[iuA] = step[:nA]; S -= S.T
            T = np.zeros((nz, nz)); T[iuZ] = step[nA:nA + nZ]; T -= T.T
            # Cayley
            QA = OA @ np.linalg.solve(np.eye(na) - S / 2, np.eye(na) + S / 2)
            QZ = OZ @ np.linalg.solve(np.eye(nz) - T / 2, np.eye(nz) + T / 2)
            nu1 = min(max(nu + step[-2], 0.0), 1.0) if free else nu
            k1 = min(max(k2 + step[-1], 0.0), 1 - nu1) if free else k2
            G1, K1, r1 = res(QA, QZ, nu1, k1); f1 = r1 @ r1
            if f1 < f:
                ok = True; break
            mu *= 4
        if not ok: break
        OA, OZ, nu, k2, G, Kk, r = QA, QZ, nu1, k1, G1, K1, r1
        if f1 < 1e-24: f = f1; break
        if f - f1 < 1e-9 * f and it > 40: f = f1; break
        f = f1; mu = max(mu / 5, 1e-10)
    return f, OA, OZ, nu, k2, G, Kk

if __name__ == "__main__":
    t0 = time.time(); n = 0; sols = []; fs = []
    while time.time() - t0 < secs:
        nu = rng.uniform(0.02, 0.98); k2 = rng.uniform(0.0, 1 - nu)
        if mode != "free": nu, k2 = map(float, mode.split(","))
        f, OA, OZ, nu, k2, G, Kk = solve(nu, k2); n += 1; fs.append(f)
        if f < 1e-18:
            ca = OA[0] ** 2; cz = OZ[0] ** 2
            sols.append((nu, k2, ca.min(), cz.min(), (np.abs(G) > 1e-6).sum(0), (np.abs(G) > 1e-6).sum(1)))
    fs = np.array(fs)
    print("nz", nz, "runs", n, "solutions", len(sols), "best nonzero residuals", np.sort(fs[fs > 1e-18])[:8])
    pos = [s for s in sols if min(s[2], s[3]) > 1e-6]
    print("solutions with all c > 1e-6:", len(pos))
    for s in (pos or sols)[:12]:
        print("  nu %.4f kappa^2 %.4f  min c_a %.2e  min c_z %.2e  n_z %s m_a %s" % (s[0], s[1], s[2], s[3], sorted(s[4]), sorted(s[5])))
