"""Check of R1-DEG1 on the rank-one 10-event contexts of the test realizations: an event w outside A with a single
A-neighbour a has delta_w = -6 s_w s_a / conj(lambda_a), so |delta_w|^2 = 36 c_w c_a / u_a.  Also the exact formula
|delta_w| = s_w (|M12|^2 + M11 |M22|)/|M12| for n_w >= 4 (M = Lambda_N - diag(3,1)) and the sharper bound with
T_w = sum_{a in N} sqrt(u_a (1 - u_a)) >= |M12|."""
import sys
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
n1 = 0; e1 = 0; n4 = 0; e4 = 0; eT = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    G = R.V.conj().T @ R.V; s = np.sqrt(R.c); E = R.E; u = 1 - 9 * R.c
    for A in range(3):
        IA = R.I[A]
        if len(IA) != 10: continue
        Om = 4 * E @ R.Pi[A] @ E
        if np.sum(np.linalg.eigvalsh((Om + Om.conj().T) / 2) > 1e-8) != 1: continue
        U_, S_, Vh = np.linalg.svd(E @ R.Pi[A]); h = U_[:, 0] * S_[0]; l = Vh[0].conj()
        lam = {a: np.vdot(l, R.V[:, a]) for a in IA}
        for Y in range(3):
            if Y == A: continue
            for w in R.I[Y]:
                g = R.V[:, w]; dl = np.vdot(l, g) - 2 * np.vdot(h, g)
                N = [a for a in IA if abs(G[a, w]) > 1e-9]
                if len(N) == 1:
                    a = N[0]; n1 += 1; e1 = max(e1, abs(dl + 6 * s[w] * s[a] / np.conj(lam[a])))
                if len(N) >= 4:
                    n4 += 1
                    M = sum(np.outer([3 * s[a], lam[a]], np.conj([3 * s[a], lam[a]])) for a in N) - np.diag([3, 1])
                    m11, m22, m12 = M[0, 0].real, M[1, 1].real, M[0, 1]
                    e4 = max(e4, abs(abs(dl) - s[w] * (abs(m12) ** 2 + m11 * abs(m22)) / abs(m12)))
                    T = sum(np.sqrt(max(u[a] * (1 - u[a]), 0)) for a in N); eT = max(eT, abs(m12) - T)
print("degree-one events: %d err %.1e;  n >= 4 events: %d exact-formula err %.1e, max(|M12| - T) = %.1e" % (n1, e1, n4, e4, eT))
