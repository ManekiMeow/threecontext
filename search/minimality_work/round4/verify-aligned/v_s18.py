"""Referee check on genuine realizations at the S18 boundary of the aligned family (kappa_9 = 0, A-sector q):
(L) 2c_x = sum_j kappa_j(1-kappa_j)|x_j|^2 for EVERY event of A, Y, Z (x_j = <u_j|g_a>, <v_j|g_y>, <m_j|g_z>),
X = P - Q, Q_aa = c_a, POS identity, theta_z = K eta_z and (N_Z) P_N C eta_z = s_z s_N, theta_y = (P - C') eta_y on the
kappa > 0 part, (U3-Y) (C^2)_ab = -s_a s_b at Y-uncovered pairs and the Frobenius budget; t = ||Pi_Z q||^2 printed."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations

def orth(V, tol=1e-10):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); return U[:, s > tol]

def run(R, ka, ky, kz):
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    psi = R.psi; IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]
    VA = R.V[:, IA]
    Wp = np.eye(R.D) - np.outer(psi, psi.conj())
    Ap = orth(Wp @ VA); Yp = orth(Wp @ R.V[:, IY]); Zs = orth(R.V[:, IZ])
    U, kap, Vh = np.linalg.svd(Ap.conj().T @ Yp)
    u = Ap @ U                       # 9 directions in A'
    nb = len(kap)
    kap = np.concatenate([kap, np.zeros(9 - nb)]) if nb < 9 else kap
    v = []; m = []
    for j in range(9):
        if kap[j] > 1e-9:
            vj = Yp @ Vh.conj().T[:, j]
            ph = np.vdot(u[:, j], vj); vj = vj * (abs(ph) / ph)      # make <u_j|v_j> = kappa_j > 0
            v.append(vj); m.append((u[:, j] - vj) / np.sqrt(2 * (1 - kap[j])))
        else:
            v.append(None); m.append(None)
    PZ = Zs @ Zs.conj().T
    pos = [j for j in range(9) if kap[j] > 1e-9]; zer = [j for j in range(9) if kap[j] <= 1e-9]
    t = [np.linalg.norm(PZ @ u[:, j]) ** 2 for j in zer]
    errPm = max(np.linalg.norm(PZ @ m[j] - m[j]) for j in pos)
    q = kap * (1 - kap) / 2
    c = R.c
    # (L) for every event
    eL = {}
    eL['A'] = max(abs(2 * c[a] - sum(kap[j] * (1 - kap[j]) * abs(np.vdot(u[:, j], R.V[:, a])) ** 2 for j in range(9))) for a in IA)
    eL['Y'] = max(abs(2 * c[y] - sum(kap[j] * (1 - kap[j]) * abs(np.vdot(v[j], R.V[:, y])) ** 2 for j in pos)) for y in IY)
    eL['Z'] = max(abs(2 * c[z] - sum(kap[j] * (1 - kap[j]) * abs(np.vdot(m[j], R.V[:, z])) ** 2 for j in pos)) for z in IZ)
    # operators in the A-basis
    s = np.real(VA.conj().T @ psi); P = np.outer(s, s)
    ua = VA.conj().T @ u            # 10 x 9 coordinates of u_j in the A-basis
    C = sum(kap[j] * np.outer(ua[:, j], ua[:, j].conj()) for j in range(9))
    Qm = sum(q[j] * np.outer(ua[:, j], ua[:, j].conj()) for j in range(9))
    K = P - C
    PY = orth(R.V[:, IY]); PY = PY @ PY.conj().T
    X = VA.conj().T @ PY @ PZ @ VA
    eX = np.abs(X - (P - Qm)).max(); eQ = np.abs(np.diag(Qm).real - c[IA]).max()
    # POS identity and minimal Re X_ab
    ep = 0; mn = 9
    for i in range(10):
        for k in range(10):
            if i == k: continue
            w = np.zeros(10, complex); w[i] = s[k]; w[k] = -s[i]
            ep = max(ep, abs(np.vdot(w, Qm @ w).real - 2 * s[i] * s[k] * X[i, k].real)); mn = min(mn, X[i, k].real)
    # theta_z = K eta_z and (N_Z)
    eT = 0; eN = 0
    for z in IZ:
        eta = VA.conj().T @ R.V[:, z]; th = VA.conj().T @ PY @ R.V[:, z]
        eT = max(eT, np.abs(th - K @ eta).max())
        N = [i for i, a in enumerate(IA) if adj[a, z]]
        sz = np.real(np.vdot(psi, R.V[:, z])); eN = max(eN, np.abs((C @ eta)[N] - sz * s[N]).max())
    # theta_y = (P - C') eta_y on kappa > 0 part
    eTY = 0
    for y in IY:
        eta = VA.conj().T @ R.V[:, y]; th = VA.conj().T @ PZ @ R.V[:, y]
        Cp_eta = sum((1 - kap[j]) / (2 * kap[j]) * ua[:, j] * np.vdot(ua[:, j], eta) for j in pos)
        qcomp = max([abs(np.vdot(ua[:, j], eta)) for j in zer] + [0])
        eTY = max(eTY, np.abs(th - (P @ eta - Cp_eta)).max(), qcomp)
    # (U3-Y)
    C2 = C @ C; eU = 0; unc = []
    for i in range(10):
        for k in range(i + 1, 10):
            a, b = IA[i], IA[k]
            if not any(adj[a, y] and adj[b, y] for y in IY):
                unc.append((i, k)); eU = max(eU, abs(C2[i, k] + s[i] * s[k]))
    lhs = sum(c[IA[i]] * c[IA[k]] for (i, k) in unc)
    ts = np.linspace(-3, 0.999, 4000)
    BY = min(np.sum((kap[:, None] ** 2 - ts[None, :]) ** 2, axis=0) / (2 * (1 - ts) ** 2))
    return kap, t, errPm, eL, eX, eQ, ep, mn, eT, eN, eTY, eU, len(unc), lhs, BY

if __name__ == "__main__":
    Rs = base_realizations() + extra_realizations() + split_realizations()
    for R in Rs:
        for ka in range(3):
            if len(R.I[ka]) != 10: continue
            for ky in range(3):
                if ky == ka: continue
                kz = 3 - ka - ky
                kap, t, errPm, eL, eX, eQ, ep, mn, eT, eN, eTY, eU, nu, lhs, BY = run(R, ka, ky, kz)
                sig = np.sum(kap * (1 - kap)) - 2
                print("%-36s A%dY%dZ%d sig=%.1e kap=%s t=%s |PzM-M|=%.0e (L)A/Y/Z=%.0e/%.0e/%.0e X=P-Q %.0e Qaa %.0e POS %.0e minReX %.1e th_z %.0e N_Z %.0e th_y %.0e U3Y %.0e #Yunc %d sum cc %.4f <= BY %.4f" % (
                    R.name[:36], ka, ky, kz, sig, np.round(np.sort(kap), 3)[[0, 1, -1]], np.round(t, 3), errPm, eL['A'], eL['Y'], eL['Z'], eX, eQ, ep, mn, eT, eN, eTY, eU, nu, lhs, BY))
