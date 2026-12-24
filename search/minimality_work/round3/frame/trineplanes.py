"""Common trine planes from low-rank Omega (entry 5).  For a 10-event context A:
 r = rank Omega, U = ker E cap A' (dim 9 - r), U0 = {m in U : (Pi_Y - Pi_Z) m perp S_A}; claim dim U0 >= 9 - 2r and
 U0 (+) (Pi_Y - Pi_Z) U0 is a sum of common trine planes reducing Pi_A, Pi_Y, Pi_Z; n_t <= 9 - r."""
from flib import *
for nm, R in all_examples():
    for a in range(3):
        if len(R.I[a]) != 10: continue
        Y, Z = [k for k in range(3) if k != a]
        I = R.I[a]; VA = R.V[:, I]; s = np.real(VA.conj().T @ R.psi)
        Om = 4 * R.E @ R.Pi[a] @ R.E
        ev = np.linalg.eigvalsh(Om); r = int((ev > 1e-9).sum())
        # basis of A' = S_A - psi
        Ap = VA @ np.linalg.svd(np.eye(10) - np.outer(s, s))[0][:, :9]
        # U = ker E on A'
        EA = R.E @ Ap; w, Vr = np.linalg.eigh(EA.conj().T @ EA); Ub = Ap @ Vr[:, w < 1e-10]
        D = R.Pi[Y] - R.Pi[Z]
        # check (Pi_Y+Pi_Z) m = m/2 on U and M_Y|U = I/4
        e1 = np.abs((R.Pi[Y] + R.Pi[Z]) @ Ub - Ub / 2).max() if Ub.shape[1] else 0
        # U0: m in U with Pi_A D m = 0
        if Ub.shape[1]:
            Mm = R.Pi[a] @ D @ Ub; w2, V2 = np.linalg.eigh(Mm.conj().T @ Mm); U0 = Ub @ V2[:, w2 < 1e-10]
        else:
            U0 = Ub
        n0 = U0.shape[1]
        # verify planes reduce all three projections and are trines
        e2 = 0
        if n0:
            Pt = D @ U0; Pt = Pt / np.linalg.norm(Pt, axis=0)
            B = np.hstack([U0, Pt]); PB = B @ B.conj().T
            for k in range(3):
                e2 = max(e2, np.abs(PB @ R.Pi[k] - R.Pi[k] @ PB).max())
        print("%-9s A=%d: rank Omega = %d, dim U = %d (9-r = %d), dim U0 = %d (>= 9-2r = %d); |(Pi_Y+Pi_Z)m - m/2| %.1e; plane commutators %.1e" % (
            nm, a, r, Ub.shape[1], 9 - r, n0, 9 - 2 * r, e1, e2))
