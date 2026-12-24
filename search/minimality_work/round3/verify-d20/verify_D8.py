"""D20-8 last identity, which only needs (T1): 3c_a(2 - 3(f_B(a)+f_C(a))) = |lam_a|^2 (nu_B + nu_C - 4||Q_a h||^2),
Q_a = projector onto span N_B(a) (+) span N_C(a).  Tested on all 10-event contexts with a one-line E-image."""
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
for R in base_realizations() + extra_realizations() + split_realizations():
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    for k in range(3):
        if len(R.I[k]) != 10: continue
        U, S, Vh = np.linalg.svd(R.E @ R.Pi[k])
        if (S > 1e-9).sum() != 1: continue
        l = Vh[0].conj(); l = l - R.psi * np.vdot(R.psi, l); l /= np.linalg.norm(l); h = R.E @ l
        others = [t for t in range(3) if t != k]
        nus = [np.vdot(l, R.Pi[t] @ l).real for t in others]
        err = 0
        for a in R.I[k]:
            lam = np.vdot(l, R.V[:, a])
            N = [x for t in others for x in R.I[t] if adj[a, x]]
            Q = R.V[:, N] @ R.V[:, N].conj().T          # neighbours are orthonormal (triangle-free)
            F = R.c[N].sum()
            lhs = 3 * R.c[a] * (2 - 3 * F); rhs = abs(lam) ** 2 * (sum(nus) - 4 * np.linalg.norm(Q @ h) ** 2)
            err = max(err, abs(lhs - rhs))
        print("%-45s ctx%d: nu_B + nu_C = %.4f, max identity error %.1e" % (R.name, k, sum(nus), err))
