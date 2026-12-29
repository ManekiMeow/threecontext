"""General form of the entry-3 specialization (no degree-one pair needed): for any a in X, Y, Z = third context,
Z_0(a) = {z in Z : z !~ a and N_Y(z) cap N_Y(a) = empty}.  Then <P_U'psi_{M_z}|Eg_z> = (1/2) s_z (1-3mu_z) exactly,
and sum_{z in Z_0(a)} c_z phi(mu_z) <= (1-c_a) tau_a, phi(mu) = (1-3mu)^2/(4mu(1-mu)).  (In degree one N_Y(a) = {b}.)"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
cnt = nz = 0; e2 = 0; worst = 0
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
                if c[a] < 1e-12 or c[a] > 1-1e-12: continue
                NYa = set(y for y in R.I[kY] if abs(G[a, y]) > 1e-9)
                sa = sv[a]; ca = c[a]
                wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa); PU = Xp - np.outer(wa, wa.conj())
                tau = np.real(np.trace(PU @ E @ E @ PU)); tot = 0
                for z in R.I[kZ]:
                    if abs(G[a, z]) > 1e-9 or c[z] < 1e-12: continue
                    if any(abs(G[y, z]) > 1e-9 for y in NYa): continue
                    Mz = [x for x in R.I[kX] if x != a and abs(G[x, z]) > 1e-9]
                    mu = sum(c[x] for x in Mz)/(1-ca)
                    psiM = V[:, Mz] @ sv[Mz] if Mz else np.zeros(d, dtype=complex)
                    val = (PU @ psiM).conj() @ (E @ V[:, z])
                    e2 = max(e2, abs(val - 0.5*sv[z]*(1-3*mu))); nz += 1
                    if 1e-12 < mu < 1-1e-12: tot += c[z]*(1-3*mu)**2/(4*mu*(1-mu))
                cnt += 1
                if tau > 1e-14: worst = max(worst, tot/((1-ca)*tau))
print("(X,a,Y) cases %d, z in Z_0(a) instances %d ; exact form err %.2e ; max budget ratio %.4f" % (cnt, nz, e2, worst))
