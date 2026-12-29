# GLOBAL-ID as pure linear algebra (no GHZ conditions): three random orthonormal 10-families sharing psi in C^d,
# d = 19 (S_A + S_B = C^19 generically: perp term must vanish) and d = 23 (perp term nonzero), plus rank-deficient
# I - Y_AB Y_AB^* (A and B sharing an extra direction) to exercise the Moore-Penrose inverse.
import numpy as np
rng = np.random.default_rng(5)
def ctx(d, psi, extra=None):
    M = rng.normal(size=(d, 10)) + 1j * rng.normal(size=(d, 10)); M[:, 0] = psi
    if extra is not None: M[:, 1] = extra
    Q, _ = np.linalg.qr(M); U, _ = np.linalg.qr(rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10)))
    return Q @ U
worst = {}
for d in (19, 23):
    for shared in (False, True):
        for t in range(20):
            psi = rng.normal(size=d) + 1j * rng.normal(size=d); psi /= np.linalg.norm(psi)
            ex = None
            if shared:
                ex = rng.normal(size=d) + 1j * rng.normal(size=d); ex -= psi * np.vdot(psi, ex); ex /= np.linalg.norm(ex)
            VA, VB, VC = ctx(d, psi, ex), ctx(d, psi, ex), ctx(d, psi)
            Yab, Ybc, Yac = VA.conj().T @ VB, VB.conj().T @ VC, VA.conj().T @ VC
            D = Yac - Yab @ Ybc
            lhs = np.eye(10) - Ybc.conj().T @ Ybc
            rhs = D.conj().T @ np.linalg.pinv(np.eye(10) - Yab @ Yab.conj().T, rcond=1e-10, hermitian=True) @ D
            U, sv, _ = np.linalg.svd(np.column_stack([VA, VB]), full_matrices=False); Q = U[:, sv > 1e-9]
            perp = VC - Q @ (Q.conj().T @ VC); Gp = perp.conj().T @ perp
            key = (d, shared)
            worst[key] = max(worst.get(key, 0), np.abs(lhs - rhs - Gp).max())
            worst[key + ('perpnorm',)] = max(worst.get(key + ('perpnorm',), 0), np.abs(Gp).max())
for k in [(19, False), (19, True), (23, False), (23, True)]:
    print("d=%d shared extra direction=%s: max identity err %.1e ; max |perp-Gram| %.2e" % (k[0], k[1], worst[k], worst[k + ('perpnorm',)]))
