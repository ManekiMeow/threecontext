"""Check of DEG-PHI (NOTES.md entry 4) on the rank-one 10-contexts of the rlz.py test realizations (general form):
for x in X: sig = sum_{a in N_A(x)} s_a lam_a satisfies 3 s_x sig = <l|g_x> - U_x phi_x, |sig|^2 <= f U, |sig|^2 <= (1-f)(1-U),
and c_x (n_x - 3 - U_x) = -Re(conj(phi_x)(<l|g_x> - U_x phi_x)) (COL), 9 f = n - U.
Run: OMP_NUM_THREADS=1 python3 check_degphi.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
worst = {'3s sig = l - U phi': 0, 'COL': 0, '9f = n - U': 0}; slack = []; nc = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        A = R.I[k]
        if len(A) != 10 or R.c[A].min() < 1e-12: continue
        E, psi = R.E, R.psi
        Om = 4 * E @ R.Pi[k] @ E; ev = np.linalg.eigvalsh((Om + Om.conj().T) / 2)
        if (ev > 1e-9).sum() != 1: continue
        VA = R.V[:, A]; u, s_, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj()
        l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l); h = E @ l
        lam = l.conj() @ VA; c = R.c; s = np.sqrt(c); uu = 1 - 9 * c
        for X in [j for j in range(3) if j != k]:
            Y = R.I[X]
            if c[Y].min() < 1e-12: continue
            nc += 1
            for y in Y:
                N = [i for i, a in enumerate(A) if adj[a, y]]; n = len(N)
                Uy = uu[[A[i] for i in N]].sum(); f = c[[A[i] for i in N]].sum()
                sig = np.sum(s[[A[i] for i in N]] * lam[N])
                phi = 2 * (h.conj() @ R.V[:, y]); ly = l.conj() @ R.V[:, y]
                worst['3s sig = l - U phi'] = max(worst['3s sig = l - U phi'], abs(3 * s[y] * sig - (ly - Uy * phi)))
                worst['COL'] = max(worst['COL'], abs(c[y] * (n - 3 - Uy) + (np.conj(phi) * (ly - Uy * phi)).real))
                worst['9f = n - U'] = max(worst['9f = n - U'], abs(9 * f - (n - Uy)))
                slack.append(min(f * Uy - abs(sig) ** 2, (1 - f) * (1 - Uy) - abs(sig) ** 2))
print("cases:", nc, " worst errors:", {k: "%.1e" % v for k, v in worst.items()})
print("min positivity slack (must be >= 0):", "%.2e" % min(slack))
