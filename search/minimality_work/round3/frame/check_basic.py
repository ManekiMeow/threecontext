"""Checks of the basic exact identities (entry 1 of NOTES.md) on every example with a 10-event context.
 (B1) y_a^* y_b = 4 <a|Pi_Y Pi_Z + Pi_Z Pi_Y|b> for a != b  (Q = I + 4(X + X^*), X = Pi_A Pi_Y Pi_Z Pi_A)
 (B2) eta_z = Pi_A g_z in span N_A(z), theta_z = Pi_A Pi_Y g_z perp span N_A(z)
 (B3) theta_z = K_Z eta_z + h_z, K_Z = X M_Z^{-1}, h_z in H_Z = Pi_A Pi_Y (S_Z cap S_A^perp)   [needs M_Z invertible]
 (B4) pair sum over N: sum_{a<b in N} Dl_ab = U^2/2 - U + 36||E psi_N||^2 + 8 sum_{a,b in N}|<Eg_a|Eg_b>|^2
 (B5) f_Y(a) = 2/3 - pi^Y_a/(9c_a) + 4 nu^E_a(Y)/(9 c_a), pi^Y_a = ||Pi_Y g_a||^2, nu^E_a(Y) = sum_{y~a}|<g_y|E|g_a>|^2
"""
from flib import *
for nm in ["10_11_29", "point-C", "point-B"]:
    R = load(nm); Adj, G = adjacency(R)
    a0 = [k for k in range(3) if len(R.I[k]) == 10][0]
    I = R.I[a0]; VA = R.V[:, I]; s = np.real(VA.conj().T @ R.psi); c = s ** 2; u = 1 - 9 * c
    I_, s_, y, Om = frame(R, a0)
    Qm = y.conj().T @ y
    Dl = np.abs(Qm) ** 2 - 9 * c[:, None] - 9 * c[None, :] + 1
    EG = R.E @ VA
    for Y in range(3):
        for Z in range(3):
            if len({a0, Y, Z}) < 3: continue
            X = VA.conj().T @ R.Pi[Y] @ R.Pi[Z] @ VA
            e1 = np.abs((Qm - np.eye(10)) - 4 * (X + X.conj().T)).max()
            MZ = VA.conj().T @ R.Pi[Z] @ VA
            e2 = 0; e3 = np.nan
            invertible = np.linalg.cond(MZ) < 1e8
            if invertible:
                KZ = X @ np.linalg.inv(MZ)
                VZ = R.V[:, R.I[Z]]; Mz = VA.conj().T @ VZ
                w, U = np.linalg.eigh(Mz.conj().T @ Mz); QZ = VZ @ U[:, w < 1e-9]
                HZ = VA.conj().T @ R.Pi[Y] @ QZ if QZ.shape[1] else np.zeros((10, 0))
                e3 = 0
            e4 = 0; e5 = 0
            for z in R.I[Z]:
                gz = R.V[:, z]; eta = VA.conj().T @ gz; th = VA.conj().T @ R.Pi[Y] @ gz
                N = np.where(Adj[I, z])[0]; Nc = np.setdiff1d(np.arange(10), N)
                e2 = max(e2, np.abs(eta[Nc]).max() if len(Nc) else 0, np.abs(th[N]).max() if len(N) else 0)
                if invertible:
                    h = th - KZ @ eta
                    if HZ.shape[1]:
                        Uh, sv, _ = np.linalg.svd(HZ, full_matrices=False); Uh = Uh[:, sv > 1e-10 * max(1, sv.max())]
                        e3 = max(e3, np.linalg.norm(h - Uh @ (Uh.conj().T @ h)))
                    else:
                        e3 = max(e3, np.linalg.norm(h))
                # B4
                Uu = u[N].sum(); psiN = VA[:, N] @ s[N]
                rhs = Uu ** 2 / 2 - Uu + 36 * np.linalg.norm(R.E @ psiN) ** 2 + 8 * (np.abs(EG[:, N].conj().T @ EG[:, N]) ** 2).sum()
                lhs = sum(Dl[x, w] for x, w in itertools.combinations(N, 2))
                e4 = max(e4, abs(lhs - rhs))
            # B5 for Y-side masses of A events
            for ia, aa in enumerate(I):
                NY = [yy for yy in R.I[Y] if Adj[aa, yy]]
                f = R.c[NY].sum(); piY = np.linalg.norm(R.Pi[Y] @ R.V[:, aa]) ** 2
                nuE = sum(abs(np.vdot(R.V[:, yy], R.E @ R.V[:, aa])) ** 2 for yy in NY)
                e5 = max(e5, abs(f - (2 / 3 - piY / (9 * c[ia]) + 4 * nuE / (9 * c[ia]))))
            print("%-9s A=%d Y=%d(%2d) Z=%d(%2d): B1 %.1e B2 %.1e B3 %s B4 %.1e B5 %.1e" % (nm, a0, Y, len(R.I[Y]), Z, len(R.I[Z]),
                  e1, e2, ("%.1e" % e3) if invertible else "n/a(M_Z sing.)", e4, e5))
