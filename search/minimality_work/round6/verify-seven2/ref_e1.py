"""Extra (not a claim of the attack result): (E1) c_x(n_x - 3 - U_x) = |phi_x|^2 U_x - conj(phi_x)<v_1|g_x> for a rank-one 10-event context A
(rewriting of Prop 3.75(d); 9 f_A(x) = n_x - U_x, sum_{a~x}|lam_a|^2 = U_x), and U_x + U_z <= 1 on edges between the two other contexts."""
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20'); import rlz
n = m = 0; e = e2 = 0; mxU = 0; names = []
for R in rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations():
    G = R.V.conj().T @ R.V
    for A in range(3):
        if len(R.I[A]) != 10: continue
        EA = R.E @ R.V[:, R.I[A]]; sv = np.linalg.svd(EA, compute_uv=False); r = int((sv > 1e-9).sum())
        U = {x: sum(1 - 9 * R.c[a] for a in R.I[A] if abs(G[a, x]) > 1e-9) for k in range(3) if k != A for x in R.I[k]}
        for x in U:
            for z in U:
                if R.ctx[x] < R.ctx[z] and abs(G[x, z]) > 1e-9: mxU = max(mxU, U[x] + U[z]); m += 1
        if r != 1: continue
        names.append(R.name); C = R.V[:, R.I[A]].conj().T @ R.E @ R.E @ R.V[:, R.I[A]]; w, W = np.linalg.eigh(C); l = R.V[:, R.I[A]] @ W[:, -1]; h = R.E @ l
        for X in range(3):
            if X == A: continue
            v1 = R.Pi[X] @ l; v2 = 2 * R.Pi[X] @ h
            for x in R.I[X]:
                g = R.V[:, x]; ph = np.vdot(v2, g); nx = sum(abs(G[a, x]) > 1e-9 for a in R.I[A])
                rhs = abs(ph) ** 2 * U[x] - np.conj(ph) * np.vdot(v1, g); e = max(e, abs(R.c[x] * (nx - 3 - U[x]) - rhs)); n += 1
print("(E1) on %d events, %d rank-one 10-contexts: max error %.1e; U_x + U_z on %d edges: max %.6f (<= 1)" % (n, len(names), e, m, mxU))
