"""Entry 3 degree-one specialization, on the rlz.py realizations: every (X, a, Y) with N_Y(a) = {b}, Z the third context.
 Checks Pi_Y g_a = (s_a/s_b) g_b, and the exact form on Z_0 = Z - (N_Z(a) u N_Z(b)):
   <P_U' psi_{M_z}| E g_z> = (1/2) s_z (1 - 3 mu_z)   (no correction term),
 and the budget  sum_{z in Z_0} c_z (1-3mu_z)^2 / (4 mu_z (1-mu_z)) <= sum_X u /4 ... (general tau, times (1-c_a))."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
cnt = 0; e1 = e2 = 0; worst = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V; sv = (V.conj().T @ psi).conj(); c = np.abs(sv)**2; u = 1 - 9*c
    for kX in range(3):
        Xp = Pis[kX] - P
        for kY in range(3):
            if kY == kX: continue
            kZ = 3 - kX - kY
            for a in R.I[kX]:
                NY = [y for y in R.I[kY] if abs(G[a, y]) > 1e-9]
                if len(NY) != 1 or c[a] < 1e-12: continue
                b = NY[0]
                if c[b] < 1e-12: continue
                e1 = max(e1, np.linalg.norm(Pis[kY] @ V[:, a] - (sv[a]/sv[b]) * V[:, b]))
                sa = sv[a]; ca = c[a]
                wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa); PU = Xp - np.outer(wa, wa.conj())
                tau = 0.25*sum(u[x] for x in R.I[kX] if x != a) - ca*u[a]/(4*(1-ca))
                tot = 0
                for z in R.I[kZ]:
                    if abs(G[a, z]) > 1e-9 or abs(G[b, z]) > 1e-9 or c[z] < 1e-12: continue
                    Mz = [x for x in R.I[kX] if x != a and abs(G[x, z]) > 1e-9]
                    mu = sum(c[x] for x in Mz)/(1-ca)
                    psiM = V[:, Mz] @ sv[Mz] if Mz else np.zeros(d, dtype=complex)
                    val = (PU @ psiM).conj() @ (E @ V[:, z])
                    e2 = max(e2, abs(val - 0.5*sv[z]*(1-3*mu)))
                    if 1e-12 < mu < 1-1e-12: tot += c[z]*(1-3*mu)**2/(4*mu*(1-mu))
                cnt += 1; worst = max(worst, tot/((1-ca)*tau) if tau > 1e-14 else 0)
print("degree-one (X,a,Y) cases: %d ; ||Pi_Y g_a - (s_a/s_b) g_b|| max %.2e ; Z_0 exact form err %.2e ; max budget ratio %.4f" % (cnt, e1, e2, worst))
