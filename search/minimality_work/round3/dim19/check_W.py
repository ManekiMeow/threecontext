# Entry 4 check (any d, block vectors): Psi^{uu} = -(W K + K W^*), Psi^{vv} = -(K W + W^* K),
# W = [<u_j|C'|v_k>], Psi = 1/4 - E^2, K = diag(kappa). Also report GF signs and Herm((K^-1 - K)W).
from lib import *
import inspect
for R_ in all_reals():
    out = []
    for k in range(3):
        for l in range(3):
            if l == k: continue
            m = 3 - k - l
            kap, p, mm, cap, secX = pair_blocks(R_, k, l)
            kap = np.asarray(kap)
            if len(kap) == 0: continue
            a = np.sqrt((1 + kap) / 2); b = np.sqrt((1 - kap) / 2)
            U = p * a + mm * b; V = p * a - mm * b
            Cp = R_.Pi[m] - R_.P
            Psi = 0.25 * np.eye(R_.D) - R_.E @ R_.E
            K = np.diag(kap)
            W = U.conj().T @ Cp @ V
            e1 = np.abs(U.conj().T @ Psi @ U + (W @ K + K @ W.conj().T)).max()
            e2 = np.abs(V.conj().T @ Psi @ V + (K @ W + W.conj().T @ K)).max()
            Nm = np.linalg.inv(K) - K
            H = Nm @ W; H = (H + H.conj().T) / 2
            out.append("(%d,%d) nb=%d err %.0e %.0e maxeig Herm(NW) %.3f" % (k, l, len(kap), e1, e2, np.linalg.eigvalsh(H).max()))
    print(R_.name); print("   " + "\n   ".join(out))
