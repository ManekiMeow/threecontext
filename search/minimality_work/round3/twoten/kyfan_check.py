"""Entry 8: SECTOR-KY FAN inequality.  Pair (X,Y), third context Z, T = Pi_X + Pi_Y - 1/2.
V = Q_Z^X + Q_Z^Y (Z-sectors), W = S_Z minus (V + psi).  On S_Z cap psi^perp, E = T, hence
   4 * (sum of the dim W smallest eigenvalues of T^2 on psi^perp) <= 4 tr(P_W E^2) = |Z| - 9 - 4 tr(P_V E^2)."""
from lib import *
import numpy as np


def orth(M, tol=1e-9):
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]


def perp_in(Sb, Xb, tol=1e-9):
    M = Xb.conj().T @ Sb
    _, s, Vh = np.linalg.svd(M); r = int((s > tol).sum()); return Sb @ Vh[r:].conj().T


for R in all_examples():
    bases = [orth(R.V[:, I]) for I in R.I]; D = R.D; psi = R.psi.reshape(-1, 1)
    for z in range(3):
        x, y = [k for k in range(3) if k != z]
        QX = perp_in(bases[z], bases[x]); QY = perp_in(bases[z], bases[y])
        parts = [M for M in (QX, QY) if M.shape[1]]
        V = orth(np.hstack(parts)) if parts else np.zeros((D, 0))
        W = perp_in(bases[z], np.hstack([V, psi]))
        T = R.Pi[x] + R.Pi[y] - 0.5 * np.eye(D)
        e1 = np.abs(R.E @ W - T @ W).max() if W.shape[1] else 0
        # eigenvalues of T^2 on psi^perp
        Pp = np.eye(D) - psi @ psi.conj().T
        Bp = orth(Pp)  # basis of psi^perp
        ev = np.sort(np.linalg.eigvalsh(Bp.conj().T @ (T @ T) @ Bp))
        k = W.shape[1]
        lhs = 4 * ev[:k].sum()
        rhs = 4 * np.real(np.trace(W.conj().T @ R.E @ R.E @ W)) if k else 0.0
        rhs2 = len(R.I[z]) - 9 - (4 * np.real(np.trace(V.conj().T @ R.E @ R.E @ V)) if V.shape[1] else 0)
        print("%-28s Z=%d (|Z|=%d) dimV=%2d dimW=%2d |EW-TW|=%.0e  4*KyFan=%.6f <= 4tr(P_W E^2)=%.6f (=%.6f)  %s"
              % (R.name, z, len(R.I[z]), V.shape[1], k, e1, lhs, rhs, rhs2, "OK" if lhs <= rhs + 1e-9 else "FAIL"))
