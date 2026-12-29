"""DEG1-LINE(c) on the rlz.py realizations (any context size n): with tau_a = tr(P_U'E^2) = sum_{x!=a}|E g_x|^2
- c_a|E g_a|^2/(1-c_a), the set Z_a = {x != a : Re T_ax <= 0} satisfies m(Z_a) <= (1-c_a)^2 u_a tau_a/(16 c_a)
(= (1-c_a) u_a/8 when n = 10, tau_a = 2c_a/(1-c_a)).  Also T_ax = 2 s_a s_x/(1-c_a) + <E g_a|E v_x> (Lemma 1.1 used)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
worst_T = 0; worst_m = -np.inf; nZ = 0; npairs = 0; n10 = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    sv = (V.conj().T @ psi).conj()
    for kx in range(3):
        Y, Z = [k for k in range(3) if k != kx]
        Xp = Pis[kx] - P; I = R.I[kx]
        for a in I:
            sa = sv[a].real; ca = sa**2
            if ca < 1e-12: continue
            ua = 1 - 9*ca
            wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa)
            PU = Xp - np.outer(wa, wa.conj())
            tau = np.trace(PU @ E @ E).real
            mZ = 0
            for x in I:
                if x == a: continue
                sx = sv[x].real
                T = V[:, a].conj() @ (Pis[Y] @ Pis[Z] + Pis[Z] @ Pis[Y]) @ V[:, x]
                T2 = 2*sa*sx/(1 - ca) + (E @ V[:, a]).conj() @ (E @ (PU @ V[:, x]))
                worst_T = max(worst_T, abs(T - T2)); npairs += 1
                if T.real <= 1e-12: mZ += sx**2; nZ += 1
            bound = (1 - ca)**2*ua*tau/(16*ca)
            worst_m = max(worst_m, mZ - bound)
            if len(I) == 10: n10 += 1; worst_m = max(worst_m, mZ - (1 - ca)*ua/8)
print("T_ax = 2 s_a s_x/(1-c_a) + <Eg_a|Ev_x>: %d ordered pairs, max err %.2e" % (npairs, worst_T))
print("m(Z_a) - bound: max %.3e (must be <= 0); pairs with Re T <= 0: %d; events in 10-event contexts: %d" % (worst_m, nZ, n10))
