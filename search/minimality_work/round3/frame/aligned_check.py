"""Aligned-family operator identities, checked on the S18 instances (boundary kappa_9 = 0 of the aligned family).
 K := K_Z = X M_Z^{-1};  claims: K = P - C  (C = sum kappa_j u_j u_j^*),  M_Y = K^2,  X = (K + K^2)/2,
 and M_Z = (I + K)/2 + (t - 1/2) q q^*  with t = <q|Pi_Z|q>  (= (I+K)/2 exactly iff t = 1/2).
 Also the neighbourhood conditions: for z in Z, compression of K to span N_A(z) is NSD with kernel eta_z;
 for y in Y: Gamma_N (P - C') eta_y = 0 where C' = sum (1-k)/(2k) u u^* (on q-perp; eta_y perp q)."""
from flib import *
np.set_printoptions(precision=4, suppress=True, linewidth=160)
for nm, Y, Z in [("point-C", 1, 2), ("point-B", 2, 1)]:
    R = load(nm); Adj, G = adjacency(R); A = 0
    I = R.I[A]; VA = R.V[:, I]; s = np.real(VA.conj().T @ R.psi)
    d = principal(R, A, Y)
    print(nm, "kappa(A,Y) =", d['kap'], " A-sector dim", d['secX'].shape[1], " sigma_AY", round(d['sigma'], 12))
    q = d['secX'][:, 0]
    t = np.real(np.vdot(q, R.Pi[Z] @ q))
    Cop = sum(d['kap'][j] * np.outer(d['u'][:, j], d['u'][:, j].conj()) for j in range(len(d['kap'])))
    C = VA.conj().T @ Cop @ VA; Pm = np.outer(s, s); qa = VA.conj().T @ q
    MY = VA.conj().T @ R.Pi[Y] @ VA; MZ = VA.conj().T @ R.Pi[Z] @ VA
    X = VA.conj().T @ R.Pi[Y] @ R.Pi[Z] @ VA
    K = X @ np.linalg.inv(MZ)
    print("  t = <q|Pi_Z|q> = %.12f" % t)
    print("  |K - (P - C)| = %.1e   |M_Y - K^2| = %.1e   |X - (K+K^2)/2| = %.1e" % (
        np.abs(K - (Pm - C)).max(), np.abs(MY - K @ K).max(), np.abs(X - (K + K @ K) / 2).max()))
    print("  |M_Z - (I+K)/2 - (t-1/2)qq*| = %.1e" % np.abs(MZ - (np.eye(10) + K) / 2 - (t - 0.5) * np.outer(qa, qa.conj())).max())
    # Z-neighbourhoods
    worst = 0; maxeig = -9
    for z in R.I[Z]:
        N = np.where(Adj[I, z])[0]; eta = VA.conj().T @ R.V[:, z]
        KN = K[np.ix_(N, N)]; KN = (KN + KN.conj().T) / 2
        w = np.linalg.eigvalsh(KN); maxeig = max(maxeig, w.max()); worst = max(worst, np.abs(KN @ eta[N]).max())
        # s_N^T C_N^{-1} s_N = 1 (C_N > 0 iff N != A)
    print("  Z-nbhds: max top eigenvalue of K_N = %.1e, max |K_N eta_N| = %.1e" % (maxeig, worst))
    vals = []
    for z in R.I[Z]:
        N = np.where(Adj[I, z])[0]; CN = C[np.ix_(N, N)]
        try:
            vals.append(s[N] @ np.linalg.solve(CN, s[N]))
        except np.linalg.LinAlgError:
            vals.append(np.nan)
    print("  s_N^T C_N^{-1} s_N over Z-nbhds:", np.round(np.real(vals), 10))
    # Y-neighbourhoods: eta_y perp q; C' on q-perp
    kap = d['kap']; Cp_op = sum((1 - kap[j]) / (2 * kap[j]) * np.outer(d['u'][:, j], d['u'][:, j].conj()) for j in range(len(kap)))
    Cp = VA.conj().T @ Cp_op @ VA
    worst = 0
    for y in R.I[Y]:
        N = np.where(Adj[I, y])[0]; eta = VA.conj().T @ R.V[:, y]
        worst = max(worst, np.abs(((Pm - Cp) @ eta)[N]).max(), abs(np.vdot(qa, eta)))
    print("  Y-nbhds: max |Gamma_N (P - C') eta_y|, |<q|eta_y>| = %.1e" % worst)
    # per-event identities <psi_Y^a|g_a> = <psi_Z^a|g_a> = s_a ?
    e1 = e2 = 0
    for ia, a in enumerate(I):
        NY = [y for y in R.I[Y] if Adj[a, y]]; NZ = [z for z in R.I[Z] if Adj[a, z]]
        sx = np.real(R.V.conj().T @ R.psi); pY = sum(sx[y] * G[y, a] for y in NY); pZ = sum(sx[z] * G[z, a] for z in NZ)
        e1 = max(e1, abs(pY - s[ia])); e2 = max(e2, abs(pZ - s[ia]))
    print("  per-event: max|<psi_Y^a|g_a> - s_a| = %.1e, max|<psi_Z^a|g_a> - s_a| = %.1e" % (e1, e2))
