"""Check of the local identity of NOTES.md entry 5 on the rank-one cases of the test realizations (kappa = 0 there):
kappa*W_a = 9 sum_{a' != a} c_a' c(N_X(a) cap N_X(a')) - (2 + u_a) f_X(a) + sum_{x in N_X(a)} (1 - U_x)|phi_x|^2
with W_a = sum_{N_X(a)} Re(conj(b_x) phi_x) summed over sector directions (here kappa*W_a := Re sum_N conj(<w|g_x>) phi_x,
w = v2 - v1)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
worst = 0; nc = 0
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
        c = R.c; uu = 1 - 9 * c
        for X in [j for j in range(3) if j != k]:
            Y = R.I[X]
            if c[Y].min() < 1e-12: continue
            nc += 1
            v1 = R.Pi[X] @ l; v2 = 2 * R.Pi[X] @ h; w = v2 - v1
            phi = {y: v2.conj() @ R.V[:, y] for y in Y}
            NA = {y: [a for a in A if adj[a, y]] for y in Y}
            for a in A:
                N = [y for y in Y if adj[a, y]]
                lhs = sum((np.conj(w.conj() @ R.V[:, y]) * phi[y]).real for y in N)
                rhs = 9 * sum(c[a2] * sum(c[y] for y in N if adj[a2, y]) for a2 in A if a2 != a) \
                      - (2 + uu[a]) * c[N].sum() + sum((1 - uu[NA[y]].sum()) * abs(phi[y]) ** 2 for y in N)
                worst = max(worst, abs(lhs - rhs))
print("cases:", nc, " worst error of the local identity: %.1e" % worst)
