"""Final checks.  (H) Hall inequality c(S) <= c(N_Y(S)) on random subsets S of every context (used in F2).
(N) c_a (1-3c(R))^2 = 4|<g_a|E y_R>|^2 <= 4||E y_R||^2 for every event a and R = N_Y(a) (general form of F3).
(L) For L = S_Z cap S_X^perp cap S_Y^perp (= S_Z cap J_XY): E l = -l/2 and ||P_L g_z||^2 <= 1 - 9c_z for z in Z (F4)."""
from lib import *
import numpy as np
rng = np.random.default_rng(1)


def orth(M, tol=1e-9):
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]


for R in all_examples():
    A = adjacency(R); n = R.n; Pis = R.Pi
    # (H)
    worstH = 1
    for x in range(3):
        I = list(R.I[x])
        for _ in range(300):
            k = rng.integers(1, len(I)); S = list(rng.choice(I, size=k, replace=False))
            for y in range(3):
                if y == x: continue
                N = [b for b in R.I[y] if A[S, b].any()]
                worstH = min(worstH, R.c[N].sum() - R.c[S].sum())
    # (N)
    worstN = 1; errN = 0
    for a in range(n):
        for y in range(3):
            if R.ctx[a] == y: continue
            nb = [b for b in R.I[y] if A[a, b]]
            yR = sum(R.V[:, b] * np.vdot(R.V[:, b], R.psi) for b in nb)
            lhs = R.c[a] * (1 - 3 * R.c[nb].sum()) ** 2
            mid = 4 * abs(np.vdot(R.V[:, a], R.E @ yR)) ** 2
            rhs = 4 * np.linalg.norm(R.E @ yR) ** 2
            errN = max(errN, abs(lhs - mid)); worstN = min(worstN, rhs - mid)
    # (L)
    outL = []
    bases = [orth(R.V[:, I]) for I in R.I]
    for z in range(3):
        x, y = [k for k in range(3) if k != z]
        M = np.hstack([bases[x], bases[y]]).conj().T @ bases[z]
        _, s, Vh = np.linalg.svd(M); r = int((s > 1e-9).sum()); L = bases[z] @ Vh[r:].conj().T
        if L.shape[1] == 0: continue
        e1 = np.abs(R.E @ L + L / 2).max()
        G = R.V[:, R.I[z]]
        sl = (1 - 9 * R.c[R.I[z]] - np.linalg.norm(L.conj().T @ G, axis=0) ** 2).min()
        outL.append("Z=%d dimL=%d |EL+L/2|=%.0e minslack=%.4f" % (z, L.shape[1], e1, sl))
    print("%-28s (H) min c(N)-c(S) = %.4f | (N) id err %.0e, min slack %.4f | (L) %s"
          % (R.name, worstH, errN, worstN, "; ".join(outL) if outL else "none"))
