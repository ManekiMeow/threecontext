"""R3-AL3 and R3-U3 on the genuine boundary realizations: Z-masses in [k-/(1+k-), k+/(1+k+)] (when C_N > 0),
Y-masses in [(1-k+)/(1+k+), (1-k-)/(1+k-)] (when kappa_- > 0), c_a in [q-/(1+q-), q+/(1+q+)];
U3: (C^2)_ab = -s_a s_b at Y-uncovered pairs, C_ab = s_a s_b at Z-uncovered pairs (+ M_Z = (I+K)/2 check), budgets."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
def orth(V, tol=1e-10):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); return U[:, s > tol]
for R in base_realizations() + extra_realizations() + split_realizations():
    for ka in range(3):
        if len(R.I[ka]) != 10: continue
        for ky in range(3):
            if ky == ka: continue
            kz = 3 - ka - ky
            G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
            psi = R.psi; IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]; VA = R.V[:, IA]
            Wp = np.eye(R.D) - np.outer(psi, psi.conj())
            Ap = orth(Wp @ VA); Yp = orth(Wp @ R.V[:, IY])
            U, kap, Vh = np.linalg.svd(Ap.conj().T @ Yp); kap = np.concatenate([kap, np.zeros(9 - len(kap))])
            ua = VA.conj().T @ (Ap @ U); s = np.real(VA.conj().T @ psi); c = s ** 2
            C = ua @ np.diag(kap) @ ua.conj().T; K = np.outer(s, s) - C
            PZ = orth(R.V[:, IZ]); PZ = PZ @ PZ.conj().T
            MZ = VA.conj().T @ PZ @ VA; eMZ = np.abs(MZ - (np.eye(10) + K) / 2).max()
            km, kp = kap.min(), kap.max(); qq = kap * (1 - kap) / 2; qm, qp = qq.min(), qq.max()
            okc = all(qm / (1 + qm) - 1e-12 <= x <= qp / (1 + qp) + 1e-12 for x in c if x > 1e-12)
            zl, zh = km / (1 + km), kp / (1 + kp)
            fz = [sum(R.c[a] for a in IA if adj[a, z]) for z in IZ if R.c[z] > 1e-12]
            fy = [sum(R.c[a] for a in IA if adj[a, y]) for y in IY if R.c[y] > 1e-12]
            yl, yh = (1 - kp) / (1 + kp), ((1 - km) / (1 + km))
            # U3
            idx = range(10); unY = []; unZ = []
            for i in idx:
                for k in range(i + 1, 10):
                    a, b = IA[i], IA[k]
                    if not any(adj[a, y] and adj[b, y] for y in IY): unY.append((i, k))
                    if not any(adj[a, z] and adj[b, z] for z in IZ): unZ.append((i, k))
            C2 = C @ C
            eY = max([abs(C2[i, k] + s[i] * s[k]) for (i, k) in unY] + [0]); eZ = max([abs(C[i, k] - s[i] * s[k]) for (i, k) in unZ] + [0])
            ts = np.linspace(-0.999, 3, 4001); BZ = min(np.sum((kap[:, None] - ts[None, :]) ** 2, 0) / (2 * (1 + ts) ** 2))
            print("%-34s A%dY%dZ%d k[%.2f,%.2f] |MZ-(I+K)/2| %.0e  c_a in bounds %s | f_Z in [%.3f,%.3f]: [%.3f,%.3f] | f_Y in [%.3f,%.3f]: [%.3f,%.3f] | Yunc %d err %.0e | Zunc %d err %.0e sum cc %.3f <= BZ %.3f" % (
                R.name[:34], ka, ky, kz, km, kp, eMZ, okc, zl, zh, min(fz), max(fz), yl, yh, min(fy), max(fy), len(unY), eY, len(unZ), eZ,
                sum(c[i] * c[k] for (i, k) in unZ), BZ))
