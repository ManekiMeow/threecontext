"""Check of R1-DEG4 on all test realizations with a rank-one 10-event context A (r = rank of E on S_A = 1).
For w in another context Y (third Z): x_w = (s_w, phi_w), phi_w = 2<h|g_w>, lambda_w = <l|g_w>, h = El,
 (1) Lambda_{N_A(w)} x_w = (3 s_w, lambda_w)   [Lemma 3.59 in C^2 coordinates (3s_a, lambda_a)]
 (2) delta_w := lambda_w - phi_w = -2<Pi_Z l|g_w>,  sum_{w in Y} |delta_w|^2 = ||2 Pi_Y Pi_Z l||^2
 (3) n_w = |N_A(w)| >= 4  =>  |delta_w|^2 >= 4 c_w (n_w - 3 - U_w)(1 - U_w),  U_w = sum_{N_A(w)} u_a.
Also the general identity (F3): 4||Pi_Y Pi_Z g_x||^2 = 6 c_x - Delta_Y(g_x) for all events of all realizations."""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
tol = 1e-9
errs = {'GF': 0, 'delta': 0, 'sum': 0, 'F3': 0}; minslack = np.inf; ncase = 0; n4 = 0; nr1 = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    G = R.V.conj().T @ R.V; s = np.sqrt(R.c); E = R.E
    # (F3) for all events, all ordered pairs
    for X in range(3):
        for Y in range(3):
            if Y == X: continue
            Z = 3 - X - Y
            for x in R.I[X]:
                g = R.V[:, x]
                D = 2 * np.vdot(g, R.Pi[Y] @ E @ g).real - 4 * np.linalg.norm(R.Pi[Y] @ E @ g) ** 2
                lhs = 4 * np.linalg.norm(R.Pi[Y] @ R.Pi[Z] @ g) ** 2
                errs['F3'] = max(errs['F3'], abs(lhs - (6 * R.c[x] - D)))
    for A in range(3):
        IA = R.I[A]
        if len(IA) != 10: continue
        Om = 4 * E @ R.Pi[A] @ E
        ev = np.linalg.eigvalsh((Om + Om.conj().T) / 2)
        if np.sum(ev > 1e-8) != 1: continue
        nr1 += 1
        # l: unit vector in S_A orth psi with E g = <l|g> h on S_A
        M = E @ R.Pi[A]                     # = h l^*
        U_, S_, Vh = np.linalg.svd(M)
        h = U_[:, 0] * S_[0]; l = Vh[0].conj()
        # fix: E g = <l|g> h  <=>  M = h l^*  (svd gives M = sigma u v^*)
        assert np.allclose(M, np.outer(h, l.conj()), atol=1e-10)
        u = 1 - 9 * R.c
        ya = np.array([[3 * s[a], np.vdot(l, R.V[:, a])] for a in IA])     # rows (3 s_a, lambda_a)
        for Y in range(3):
            if Y == A: continue
            Z = 3 - A - Y
            sumd = 0
            for w in R.I[Y]:
                g = R.V[:, w]; lam = np.vdot(l, g); phi = 2 * np.vdot(h, g)
                N = [a for a in IA if abs(G[a, w]) > tol]
                Lam = sum(np.outer(ya[i], ya[i].conj()) for i, a in enumerate(IA) if a in N)
                xw = np.array([s[w], phi])
                errs['GF'] = max(errs['GF'], np.abs(Lam @ xw - np.array([3 * s[w], lam])).max())
                dl = lam - phi
                errs['delta'] = max(errs['delta'], abs(dl + 2 * np.vdot(R.Pi[Z] @ l, g)))
                sumd += abs(dl) ** 2
                n = len(N); Uw = sum(u[a] for a in N); ncase += 1
                if n >= 4:
                    n4 += 1
                    minslack = min(minslack, abs(dl) ** 2 - 4 * R.c[w] * (n - 3 - Uw) * (1 - Uw))
            errs['sum'] = max(errs['sum'], abs(sumd - np.linalg.norm(2 * R.Pi[Y] @ R.Pi[Z] @ l) ** 2))
print("rank-one 10-event contexts:", nr1, " events w checked:", ncase, " with n_w >= 4:", n4)
print("errors:", {k: "%.1e" % v for k, v in errs.items()})
print("min slack of (3) over n_w >= 4: %.3e" % minslack)
