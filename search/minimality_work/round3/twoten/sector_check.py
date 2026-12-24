"""Entry 5: SECTOR LEMMA and SECTOR BUDGET.
For contexts Y, X (third Z) let Q = S_Y cap S_X^perp (the Y-side sector of the pair (X,Y)).
 (S1) E q = Pi_Z q - q/2 for q in Q, and P_Q E^2 P_Q = P_Q/4.
 (S2) For the two sectors Q^X, Q^Z of Y:  4 tr(P_V E^2) = dim V - 8 sum_i t_i  (V = Q^X + Q^Z),
      t_i = c_i Re b_i/(1-c_i^2), c_i in (0,1) principal cosines of (Q^X, Q^Z) with principal vectors a_i, b_i,
      b_i := <a_i|Pi_Z Pi_X|b'_i>;  and 4 tr(P_V E^2) <= 4 tr(Pi_Y E^2) = |Y| - 9.  Each t_i <= 1/8."""
from lib import *
import numpy as np
import scipy.linalg as sla


def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]


def nullspace_in(Sb, Xb, tol=1e-9):
    """orthonormal basis of span(Sb) cap span(Xb)^perp"""
    M = Xb.conj().T @ Sb
    if M.size == 0: return Sb
    _, s, Vh = np.linalg.svd(M)
    r = int((s > tol).sum()); N = Vh[r:].conj().T
    return Sb @ N


for R in all_examples():
    E = R.E; E2 = E @ E; D = R.D
    bases = [orth(R.V[:, I]) for I in R.I]
    Pis = R.Pi
    print("==", R.name, "sizes", [len(I) for I in R.I], "d", D)
    for y in range(3):
        others = [k for k in range(3) if k != y]
        secs = {}
        for x in others:
            z = [k for k in range(3) if k not in (x, y)][0]
            Q = nullspace_in(bases[y], bases[x])
            secs[x] = Q
            if Q.shape[1] == 0: continue
            e1 = np.abs(E @ Q - (Pis[z] @ Q - Q / 2)).max()
            e2 = np.abs(Q.conj().T @ E2 @ Q - np.eye(Q.shape[1]) / 4).max()
            print("   Y=%d X=%d: dim sector %d, |Eq-(Pi_Z q - q/2)| %.1e, |Q*E^2Q - 1/4| %.1e"
                  % (y, x, Q.shape[1], e1, e2))
        QX, QZ = secs[others[0]], secs[others[1]]
        if QX.shape[1] and QZ.shape[1]:
            X, Z = others[0], others[1]
            V = orth(np.hstack([QX, QZ]))
            lhs = 4 * np.real(np.trace(V.conj().T @ E2 @ V))
            # principal vectors of (QX, QZ)
            U, s, Wh = np.linalg.svd(QX.conj().T @ QZ)
            A_ = QX @ U; B_ = QZ @ Wh.conj().T
            t = []
            for i, c in enumerate(s):
                if 1e-9 < c < 1 - 1e-9:
                    b = np.vdot(A_[:, i], Pis[Z] @ (Pis[X] @ B_[:, i]))  # <a|Pi_Z Pi_X|b>
                    t.append(c * b.real / (1 - c * c))
            rhs = V.shape[1] - 8 * sum(t)
            budget = len(R.I[y]) - 9
            print("   Y=%d both sectors: cosines %s, 4tr(P_V E^2) = %.6f, formula %.6f, budget |Y|-9 = %d, t_i %s"
                  % (y, np.round(s, 4), lhs, rhs, budget, np.round(t, 4)))
