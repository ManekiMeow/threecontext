"""Referee check of the SUBSPACE identities of the aligned calculus on synthetic aligned configurations
(random kappa with sum kappa(1-kappa) = 2, Y-sector dim ys, Z-sector dim zs in generic position in R, complex random
ONBs of S_A, S_Y, S_Z with psi in the span, rephased so that s > 0).  Lemma 1.1 is NOT available here (no GHZ
structure), so (L) itself is not tested; tested are the subspace facts used by the claims:
 E on T_j, 4||E g||^2 = sum (2k-1)^2|x_j|^2 + ||sector||^2 for g in S_A, S_Y, S_Z;  M_Z, M_Y, X = P - Q (both orders);
 X^(Y) = Pi_Y Pi_Z Pi_A Pi_Y = P - sum q v v^* (zero on Ysec), X^(Z) = Pi_Z Pi_A Pi_Y Pi_Z = P - sum q m m^* (zero on Z'');
 for ys = 0: X^(Y) = M^(Y)_Z + M^(Y)_A/2 - I/2;  Phi = [<a|R_Z|y>] co-isometry, Phi s_Y = s_A, G_AY = K Phi;
 G_AZ G_AZ^* = (I+K)/2, (K G_AZ)_az = <a|Pi_Y|z>, X^(Z) (Z-basis) = G^* K G;  Parseval of zeta_z = M_Z^{-1/2} eta_z and
 omega_y = K^{-1} eta_y;  C' - Q > 0 on psi^perp; theta_z = K eta_z, theta_y = (P - C') eta_y."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

def proj(V):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); U = U[:, s > 1e-10]; return U @ U.conj().T

def rand_onb_with_psi(S, psi, rng):
    """random ONB of the column span of S (orthonormal columns), rephased so that <g|psi> > 0."""
    n = S.shape[1]
    W = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); U, _ = np.linalg.qr(W)
    V = S @ U
    ov = V.conj().T @ psi
    return V * (ov / np.abs(ov))[None, :]

def kappas(rng):
    # random kappa_j in (0,1) with sum (kappa - 1/2)^2 = 1/4
    while True:
        e = rng.normal(size=9); e /= np.linalg.norm(e)
        k = (1 + e) / 2
        if k.min() > 1e-3 and k.max() < 1 - 1e-3: return k

def run(seed, ys, zs):
    rng = np.random.default_rng(seed)
    kap = kappas(rng); lam = np.sqrt((1 - kap) / 2); q = kap * (1 - kap) / 2
    D = 1 + 18 + ys + zs + 2
    I = np.eye(D, dtype=complex); psi = I[:, 0]
    u = []; v = []; m = []; p = []
    for j in range(9):
        pp = I[:, 1 + 2 * j]; mm = I[:, 2 + 2 * j]
        u.append(np.sqrt((1 + kap[j]) / 2) * pp + lam[j] * mm); v.append(np.sqrt((1 + kap[j]) / 2) * pp - lam[j] * mm)
        m.append(mm); p.append(pp)
    Rb = I[:, 19:]
    Ysec = Rb[:, :ys]
    Zsec = np.linalg.qr(Rb @ (rng.normal(size=(Rb.shape[1], zs)) + 1j * rng.normal(size=(Rb.shape[1], zs))))[0] if zs else Rb[:, :0]
    SA = np.column_stack([psi] + u); SY = np.column_stack([psi] + v + ([Ysec] if ys else []))
    SZ = np.column_stack([psi] + m + ([Zsec] if zs else []))
    PA, PY, PZ = proj(SA), proj(SY), proj(SZ)
    F = PA + PY + PZ; P = np.outer(psi, psi.conj()); E = F - 1.5 * np.eye(D) - 1.5 * P
    VA = rand_onb_with_psi(SA, psi, rng); VY = rand_onb_with_psi(proj(SY) @ np.linalg.qr(SY)[0], psi, rng)
    VY = rand_onb_with_psi(np.linalg.qr(SY)[0], psi, rng); VZ = rand_onb_with_psi(np.linalg.qr(SZ)[0], psi, rng)
    err = {}
    # E-norm identity for every basis vector
    def enorm_err(g, basis, sector_proj):
        coef = np.array([np.vdot(b, g) for b in basis])
        rhs = np.sum((2 * kap - 1) ** 2 * np.abs(coef) ** 2) + np.linalg.norm(sector_proj @ g) ** 2
        return abs(4 * np.linalg.norm(E @ g) ** 2 - rhs)
    PYs = proj(Ysec) if ys else np.zeros((D, D)); PZs = proj(Zsec) if zs else np.zeros((D, D))
    err['Enorm'] = max([enorm_err(VA[:, i], u, np.zeros((D, D))) for i in range(10)] +
                       [enorm_err(VY[:, i], v, PYs) for i in range(VY.shape[1])] +
                       [enorm_err(VZ[:, i], m, PZs) for i in range(VZ.shape[1])])
    s = np.real(VA.conj().T @ psi); Pm = np.outer(s, s); Id = np.eye(10)
    ua = VA.conj().T @ np.column_stack(u)
    C = ua @ np.diag(kap) @ ua.conj().T; K = Pm - C; Qm = ua @ np.diag(q) @ ua.conj().T
    Cp = ua @ np.diag((1 - kap) / (2 * kap)) @ ua.conj().T
    MZ = VA.conj().T @ PZ @ VA; MY = VA.conj().T @ PY @ VA
    X = VA.conj().T @ PY @ PZ @ VA; X2 = VA.conj().T @ PZ @ PY @ VA
    err['MZ'] = np.abs(MZ - (Id + K) / 2).max(); err['MY'] = np.abs(MY - K @ K).max()
    err['X'] = max(np.abs(X - (Pm - Qm)).max(), np.abs(X2 - (Pm - Qm)).max())
    # X^(Y), X^(Z) as operators
    XYop = PY @ PZ @ PA @ PY; XZop = PZ @ PA @ PY @ PZ
    XYth = P - sum(q[j] * np.outer(v[j], v[j].conj()) for j in range(9))
    XZth = P - sum(q[j] * np.outer(m[j], m[j].conj()) for j in range(9))
    err['XY'] = np.abs(XYop - XYth).max(); err['XZ'] = np.abs(XZop - XZth).max()
    if ys == 0:
        err['XYlin'] = np.abs(XYop - (PY @ PZ @ PY + PY @ PA @ PY / 2 - PY / 2)).max()
    # Phi and G_AY
    RZ = 2 * PZ - np.eye(D)
    Phi = VA.conj().T @ RZ @ VY; sY = np.real(VY.conj().T @ psi)
    GAY = VA.conj().T @ VY
    err['Phi_coiso'] = np.abs(Phi @ Phi.conj().T - Id).max(); err['Phi_s'] = np.abs(Phi @ sY - s).max()
    err['G=KPhi'] = np.abs(GAY - K @ Phi).max()
    # G_AZ
    GAZ = VA.conj().T @ VZ
    err['GG*'] = np.abs(GAZ @ GAZ.conj().T - (Id + K) / 2).max()
    err['KG'] = np.abs(K @ GAZ - VA.conj().T @ PY @ VZ).max()
    XZb = VZ.conj().T @ PA @ PY @ VZ
    err['XZ=G*KG'] = np.abs(XZb - GAZ.conj().T @ K @ GAZ).max()
    # Parseval of main parts
    MZh = np.linalg.inv(np.real_if_close(np.linalg.cholesky(MZ)).conj().T) if False else None
    w_, U_ = np.linalg.eigh(MZ); MZm12 = U_ @ np.diag(w_ ** -0.5) @ U_.conj().T
    zeta = MZm12 @ GAZ; omega = np.linalg.inv(K) @ GAY
    err['Pars_zeta'] = np.abs(zeta @ zeta.conj().T - Id).max(); err['Pars_omega'] = np.abs(omega @ omega.conj().T - Id).max()
    # zeta = main coordinates (s_z, c_j) mapped by psi->psi, m_j->u_j ; omega = (s_y, -b_j) mapped psi->psi, v_j->-u_j
    J = np.outer(psi, psi.conj()) + sum(np.outer(u[j], m[j].conj()) for j in range(9))
    Jp = np.outer(psi, psi.conj()) - sum(np.outer(u[j], v[j].conj()) for j in range(9))
    err['zeta=main'] = np.abs(zeta - VA.conj().T @ J @ VZ).max(); err['omega=main'] = np.abs(omega - VA.conj().T @ Jp @ VY).max()
    # C' - Q > 0 on psi^perp
    W = Id - Pm
    ev = np.linalg.eigvalsh(W @ (Cp - Qm) @ W); err['minpos(C\'-Q) on psi^perp'] = -np.sort(ev)[1]  # one zero eigenvalue (psi)
    # theta_z = K eta_z, theta_y = (P - C') eta_y
    err['theta_z'] = np.abs(VA.conj().T @ PY @ VZ - K @ GAZ).max()
    err['theta_y'] = np.abs(VA.conj().T @ PZ @ VY - (Pm - Cp) @ GAY).max()
    return err

if __name__ == "__main__":
    worst = {}
    for seed in range(1, 9):
        for (ys, zs) in [(0, 0), (0, 2), (2, 0), (1, 1), (2, 2), (0, 1)]:
            e = run(seed, ys, zs)
            for k, val in e.items(): worst[k] = max(worst.get(k, -1e9), val)
    for k, val in worst.items(): print("%-28s worst %.2e" % (k, val))
