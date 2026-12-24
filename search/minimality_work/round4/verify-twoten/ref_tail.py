"""Referee: one-line-tail identities used in NT (steps 1-4, 6), on every (realization, context Z) of rlz.py where
E vanishes on W = S_Z - (psi + V), V = sum of the two Z-sectors, and dim V = 1 (tail line l).  For X != Z:
v1 = Pi_X l, v2 = 2 Pi_X E l, phi_x = <v2|g_x>, lam_a = <l|g_a>:
 (T1) |lam_a|^2 = 1 - 9c_a;  (EF) <g_a|g_x> = 3 s_a conj(s_x) + conj(lam_a) phi_x on edges;
 (ROW) 3c_a(1-3f_X(a)) = |lam_a|^2(<l|v2> - sum_{N_X(a)}|phi_x|^2)  [valid when v2 = v1; general form uses <l|v2>];
 (COL) 3c_x(1-3f_Z(x)) = <v2|g_x><g_x|v1> - |phi_x|^2 sum_{N_Z(x)}|lam_a|^2;
 (GRAM) <g_a|Pi_X|g_a'> = (3/4)s_a s_a' + (nu - 1/4) conj(lam_a) lam_a'  (a != a'),  nu = ||v1||^2;
 (DB) on pairs a,a' with disjoint X-neighbourhoods: conj(r_a) r_a' = -3/(4nu-1), r = lam/s."""
import sys; sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round4/verify-twoten')
from ref_checks import *

for R in realizations():
    B = [orth(R.V[:, I]) for I in R.I]; D = R.D; psi = R.psi.reshape(-1, 1); E = R.E; A = adj(R); s = sv(R)
    for z in range(3):
        x0, y0 = [k for k in range(3) if k != z]
        parts = [M for M in (perp_in(B[z], B[x0]), perp_in(B[z], B[y0])) if M.shape[1]]
        V = orth(np.hstack(parts)) if parts else np.zeros((D, 0))
        W = perp_in(B[z], np.hstack([V, psi]))
        if V.shape[1] != 1 or np.linalg.norm(E @ W) > 1e-8: continue
        l = V[:, 0]; Z = list(R.I[z]); lam = np.array([np.vdot(l, R.V[:, a]) for a in Z])
        errs = {"T1": np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[Z])).max()}
        for X in (x0, y0):
            v1 = R.Pi[X] @ l; v2 = 2 * R.Pi[X] @ (E @ l); nu = np.vdot(v1, v1).real
            phi = {b: np.vdot(v2, R.V[:, b]) for b in R.I[X]}
            ef = row = col = gram = db = 0; ndb = 0
            for i, a in enumerate(Z):
                N = [b for b in R.I[X] if A[a, b]]
                for b in N:
                    ef = max(ef, abs(np.vdot(R.V[:, a], R.V[:, b]) - 3 * s[a] * np.conj(s[b]) - np.conj(lam[i]) * phi[b]))
                f = R.c[N].sum()
                row = max(row, abs(3 * R.c[a] * (1 - 3 * f) - abs(lam[i]) ** 2 * (np.vdot(l, v2) - sum(abs(phi[b]) ** 2 for b in N))))
                for j, a2 in enumerate(Z):
                    if a2 == a: continue
                    gv = np.vdot(R.V[:, a], R.Pi[X] @ R.V[:, a2])
                    gram = max(gram, abs(gv - (0.75 * s[a] * np.conj(s[a2]) + (nu - 0.25) * np.conj(lam[i]) * lam[j])))
                    N2 = [b for b in R.I[X] if A[a2, b]]
                    if not set(N) & set(N2) and abs(4 * nu - 1) > 1e-9 and R.c[a] > 1e-12 and R.c[a2] > 1e-12:
                        ndb += 1; ra, rb = lam[i] / s[a], lam[j] / s[a2]
                        db = max(db, abs(np.conj(ra) * rb + 3 / (4 * nu - 1)))
            for b in R.I[X]:
                N = [a for a in Z if A[a, b]]; f = R.c[N].sum()
                rhs = np.vdot(v2, R.V[:, b]) * np.vdot(R.V[:, b], v1) - abs(phi[b]) ** 2 * sum(abs(lam[Z.index(a)]) ** 2 for a in N)
                col = max(col, abs(3 * R.c[b] * (1 - 3 * f) - rhs))
            errs["X%d" % X] = "nu=%.3f |v2-v1|=%.1e EF %.0e ROW %.0e COL %.0e GRAM %.0e DB(%d pairs) %.0e" % (
                nu, np.linalg.norm(v2 - v1), ef, row, col, gram, ndb, db)
        print("%-44s Z=%d (|Z|=%d): T1 %.0e | %s" % (R.name, z, len(Z), errs["T1"], " | ".join(errs[k] for k in errs if k != "T1")))
