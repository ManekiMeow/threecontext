"""Synthetic check of the linear algebra of entries 1, 3, 4 (seven-plane normal form): a configuration of three
subspaces S_A, S_B, S_C (dims 10, 10, 10) containing psi, with seven common trine planes, the near-trine plane N and the
tail data (alpha, l_perp, b', c') chosen to satisfy the triple constraint (S2).  NOT a GHZ realization (no events):
it checks only identities that are consequences of the subspace geometry + tr(Pi_A Pi_B Pi_C) = 0."""
import numpy as np
rng = np.random.default_rng(3)
def run(alpha, t, s):
    L = np.sqrt(1 - alpha**2)
    # solve L^2 cos t cos s <b'|c'> = -(3/8) alpha^2 for cos r
    bc = -(3/8) * alpha**2 / (L**2 * np.cos(t) * np.cos(s))
    cr = (bc - np.cos(t)*np.cos(s)) / (np.sin(t)*np.sin(s))
    if abs(cr) > 1: return None
    r = np.arccos(cr)
    d = 1 + 14 + 2 + 3
    Q, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d)))  # random unitary frame
    e = [Q[:, i] for i in range(d)]
    psi = e[0]
    trine = lambda k, ang: np.cos(ang)*e[1+2*k] + np.sin(ang)*e[2+2*k]
    m, ph = e[15], e[16]
    E1, E2, E3 = e[17], e[18], e[19]
    lperp = L*E1; l = alpha*ph + lperp
    bp = np.cos(t)*E1 + np.sin(t)*E2
    cp = np.cos(s)*E1 + np.sin(s)*(np.cos(r)*E2 + np.sin(r)*E3)
    yN = m/2 + np.sqrt(3)/2*ph; zN = m/2 - np.sqrt(3)/2*ph
    proj = lambda vs: sum(np.outer(v, v.conj()) for v in vs)
    PA = proj([psi] + [trine(k, 0) for k in range(7)] + [l, m])
    PB = proj([psi] + [trine(k, 2*np.pi/3) for k in range(7)] + [yN, bp])
    PC = proj([psi] + [trine(k, 4*np.pi/3) for k in range(7)] + [zN, cp])
    P = np.outer(psi, psi.conj()); I = np.eye(d)
    E = PA + PB + PC - 1.5*I - 1.5*P
    out = {}
    out['triple'] = abs(np.trace(PA @ PB @ PC))
    # rank of E on S_A
    VA = np.column_stack([psi] + [trine(k, 0) for k in range(7)] + [l, m])
    sv = np.linalg.svd(E @ VA, compute_uv=False); out['rankE_A'] = int((sv > 1e-9).sum())
    h = E @ l; out['|h|^2-1/4'] = abs(np.linalg.norm(h)**2 - 0.25)
    out['R2'] = abs(l.conj() @ PB @ PC @ l)
    # U = A' - Cl ; U0
    Ub = np.column_stack([trine(k, 0) for k in range(7)] + [m])
    out['R1'] = np.abs((PB + PC) @ Ub - Ub/2).max()
    M = PA @ (PB - PC) @ Ub; svs = np.linalg.svd(M, compute_uv=False); out['n_t'] = 8 - int((svs > 1e-9).sum())
    PU = Ub @ Ub.conj().T
    kap = PU @ (PB - PC) @ l
    out['kappa=(s3/2)alpha m'] = np.abs(kap - np.sqrt(3)/2*alpha*m).max()
    out['PU PB l = kap/2'] = np.abs(PU @ PB @ l - kap/2).max()
    nuB = np.linalg.norm(PB @ l)**2
    Mf = P + PU/4 + nuB*np.outer(l, l.conj()) + (np.outer(kap, l.conj()) + np.outer(l, kap.conj()))/2
    out['Gram PA PB PA'] = np.abs(PA @ PB @ PA - Mf).max()
    v1 = PB @ l; v2 = 2 * PB @ h
    out['<l|v2>=nu'] = abs(l.conj() @ v2 - nuB); out['PU v2 = kap'] = np.abs(PU @ v2 - kap).max()
    out['nu formula'] = abs(nuB - (0.75*alpha**2 + abs(bp.conj() @ lperp)**2))
    w = v2 - v1
    out['w formula'] = np.abs(w - (np.sqrt(3)/2*alpha*yN + 2*bp*(bp.conj() @ cp)*(cp.conj() @ lperp))).max()
    out['nuB+nuC<=1'] = nuB + np.linalg.norm(PC @ l)**2
    # principal cosines of (A', B'): eigenvalues of compressed PB on A'
    Ap = np.column_stack([trine(k, 0) for k in range(7)] + [l, m])
    cos2 = np.sort(np.linalg.eigvalsh(Ap.conj().T @ PB @ Ap))
    out['#cos=1/2'] = int(np.sum(abs(cos2 - 0.25) < 1e-9))
    k8k9 = np.sqrt(abs(np.prod(cos2[np.abs(cos2-0.25) > 1e-9])))
    out['k8k9=|Pb l_perp|/2'] = abs(k8k9 - abs(bp.conj() @ lperp)/2)
    kk = np.sqrt(np.clip(cos2, 0, 1)); sig = np.sum(kk*(1-kk)) - 2
    out['sigma_AB'] = sig; out['sigma>=0 iff'] = (sig >= -1e-12) == (abs(bp.conj() @ lperp) >= nuB**2 - 1e-12)
    # E on S_B: rank and formulas
    VB = np.column_stack([psi] + [trine(k, 2*np.pi/3) for k in range(7)] + [yN, bp])
    svB = np.linalg.svd(E @ VB, compute_uv=False); out['rankE_B'] = int((svB > 1e-9).sum())
    out['E b_N'] = np.abs(E @ yN - np.sqrt(3)/2*alpha*l).max()
    beta = bp.conj() @ lperp
    out['E b\''] = np.abs(E @ bp - (beta*l + np.outer(cp, cp.conj()) @ bp - bp/2)).max()
    # (B,C) slack: 3/4 alpha^2 <= k9(1-k9)
    k9 = abs(bp.conj() @ cp)
    out['(B,C) slack ok'] = 0.75*alpha**2 <= k9*(1-k9) + 1e-12
    return out
cnt = 0
for alpha in [0.2, 0.35, 0.5]:
    for t in [0.3, 0.7, 1.1]:
        for s in [0.4, 0.9, 1.3]:
            o = run(alpha, t, s)
            if o is None: continue
            cnt += 1
            if cnt <= 3 or cnt % 6 == 0:
                print(alpha, t, s, {k: (round(v, 16) if isinstance(v, float) else v) for k, v in o.items()})
print("configurations:", cnt)
