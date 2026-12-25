"""General (any adjacent a in X, b in Y) form of the identity behind DEG1-COL, tested on the rlz.py realizations:
s_b(1 - 3c_a - 3m) = 2 s_a (1 - m/(1-c_a)) <E g_a|g_b> + 2 <E P_U' psi_M|g_b>,  M = N_X(b) - a, U' = X' cap w_a^perp.
(For N_Y(a) = {b}, <E g_a|g_b> = (s_a/s_b - 3 s_a s_b)/2 turns this into DEG1-COL.)"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
worst = 0; cnt = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V; sv = (V.conj().T @ psi).conj()   # s_x = <psi|g_x>
    for kx in range(3):
        Xp = Pis[kx] - P
        for ky in range(3):
            if ky == kx: continue
            for b in R.I[ky]:
                N = [x for x in R.I[kx] if abs(G[x, b]) > 1e-9]
                for a in N:
                    sa = sv[a]; ca = abs(sa)**2
                    if ca < 1e-12 or ca > 1 - 1e-12: continue
                    wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa)
                    PU = Xp - np.outer(wa, wa.conj())
                    M = [x for x in N if x != a]; m = sum(abs(sv[x])**2 for x in M)
                    psiM = V[:, M] @ sv[M] if M else np.zeros(d, dtype=complex)
                    lhs = np.conj(sv[b]) * (1 - 3*ca - 3*m)
                    rhs = 2*np.conj(sa)*(1 - m/(1 - ca))*((E @ V[:, a]).conj() @ V[:, b]) + 2*((E @ (PU @ psiM)).conj() @ V[:, b])
                    worst = max(worst, abs(lhs - rhs)); cnt += 1
print("general identity behind DEG1-COL: %d (a, b) edges of %d realizations, max err %.2e" % (cnt, len(Rs), worst))
