"""round5/aligned2 checks.
(1) subspace identities of entry 1 (dichotomy forms) on synthetic aligned subspace models (complex, with sectors);
(2) mixed family kappa in {1/3,2/3}: (M-b) phi(N) <= 1 for 4-sets, = 1 iff P1 1_N = 0, then C_N^{-1} s_N = (5/2) s_N;
    (M-d) zeta-Gram (5/8) s s' (6k-8); Y-side analogues (size 2 / size 5) and omega-Gram formulas;
    M_Z, M_Y closed forms.  Models: flat psi-coefficients s_a = 1/sqrt10 (then (L) for A holds automatically)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, itertools

def proj(V):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); U = U[:, s > 1e-10]; return U @ U.conj().T

def rand_onb_with_psi(S, psi, rng):
    n = S.shape[1]
    W = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); U, _ = np.linalg.qr(W)
    V = S @ U; ov = V.conj().T @ psi
    return V * (ov / np.abs(ov))[None, :]

def kappas(rng):
    while True:
        e = rng.normal(size=9); e /= np.linalg.norm(e); k = (1 + e) / 2
        if k.min() > 1e-3 and k.max() < 1 - 1e-3: return k

def check_dichotomy(seed, ys, zs):
    rng = np.random.default_rng(seed)
    kap = kappas(rng); lam = np.sqrt((1 - kap) / 2)
    D = 1 + 18 + ys + zs + 2; I = np.eye(D, dtype=complex); psi = I[:, 0]
    u = []; v = []; m = []
    for j in range(9):
        pp = I[:, 1 + 2 * j]; mm = I[:, 2 + 2 * j]
        u.append(np.sqrt((1 + kap[j]) / 2) * pp + lam[j] * mm); v.append(np.sqrt((1 + kap[j]) / 2) * pp - lam[j] * mm); m.append(mm)
    Rb = I[:, 19:]; Ysec = Rb[:, :ys]
    Zsec = np.linalg.qr(Rb @ (rng.normal(size=(Rb.shape[1], zs)) + 1j * rng.normal(size=(Rb.shape[1], zs))))[0] if zs else Rb[:, :0]
    SA = np.column_stack([psi] + u); SY = np.column_stack([psi] + v + ([Ysec] if ys else [])); SZ = np.column_stack([psi] + m + ([Zsec] if zs else []))
    PA, PY, PZ = proj(SA), proj(SY), proj(SZ)
    VA = rand_onb_with_psi(SA, psi, rng); VY = rand_onb_with_psi(np.linalg.qr(SY)[0], psi, rng); VZ = rand_onb_with_psi(np.linalg.qr(SZ)[0], psi, rng)
    U = np.column_stack(u); Vv = np.column_stack(v); M = np.column_stack(m)
    sA = (psi.conj() @ VA).real; sY = (psi.conj() @ VY).real; sZ = (psi.conj() @ VZ).real
    a = U.conj().T @ VA; b = Vv.conj().T @ VY; c = M.conj().T @ VZ
    rY = VY - np.outer(psi, sY) - Vv @ b; qZ = VZ - np.outer(psi, sZ) - M @ c
    err = 0
    err = max(err, np.abs(VA.conj().T @ VY - (np.outer(sA, sY) + a.conj().T @ np.diag(kap) @ b)).max())
    err = max(err, np.abs(VA.conj().T @ PZ @ VY - (np.outer(sA, sY) - a.conj().T @ np.diag((1 - kap) / 2) @ b)).max())
    err = max(err, np.abs(VA.conj().T @ VZ - (np.outer(sA, sZ) + a.conj().T @ np.diag(lam) @ c)).max())
    err = max(err, np.abs(VA.conj().T @ PY @ VZ - (np.outer(sA, sZ) - a.conj().T @ np.diag(kap * lam) @ c)).max())
    err = max(err, np.abs(VY.conj().T @ VZ - (np.outer(sY, sZ) - b.conj().T @ np.diag(lam) @ c + rY.conj().T @ qZ)).max())
    err = max(err, np.abs(VY.conj().T @ PA @ VZ - (np.outer(sY, sZ) + b.conj().T @ np.diag(kap * lam) @ c)).max())
    # eta-forms: <y|z> = eta_y^* K^{-1} eta_z + <r_y|q_z>  (A-coordinates)
    Pm = np.outer(sA, sA); ua = VA.conj().T @ U; C = ua @ np.diag(kap) @ ua.conj().T; K = Pm - C
    etaY = VA.conj().T @ VY; etaZ = VA.conj().T @ VZ
    err = max(err, np.abs(VY.conj().T @ VZ - (etaY.conj().T @ np.linalg.inv(K) @ etaZ + rY.conj().T @ qZ)).max())
    return err

def mixed_model(m, rng, forced=()):
    """A-coordinates: s = 1/sqrt10 * ones; P1 = random rank-m projector perp to s and to the vectors in forced."""
    s = np.ones(10) / np.sqrt(10)
    B = np.column_stack([s] + list(forced))
    Qb, _ = np.linalg.qr(B)
    comp = np.eye(10) - Qb @ Qb.T
    W = comp @ (rng.normal(size=(10, m)) + 1j * rng.normal(size=(10, m)))
    Q1, _ = np.linalg.qr(W); P1 = Q1 @ Q1.conj().T
    P = np.outer(s, s); P2 = np.eye(10) - P - P1
    C = P1 / 3 + 2 * P2 / 3; Cp = P1 + P2 / 4
    return s, P, P1, P2, C, Cp

def phi(Cm, s, N):
    N = list(N); return np.real(s[N] @ np.linalg.solve(Cm[np.ix_(N, N)], s[N]))

def check_mixed(seed):
    rng = np.random.default_rng(seed); out = {}
    m = int(rng.integers(1, 7))
    s, P, P1, P2, C, Cp = mixed_model(m, rng)
    K = P - C; I = np.eye(10)
    out['MZ form'] = np.abs((I + K) / 2 - (5 / 6 * P + I / 6 + P1 / 6)).max()
    out['MY form'] = np.abs(K @ K - (5 / 9 * P + 4 / 9 * I - P1 / 3)).max()
    out['X=1/9 offdiag'] = np.abs((K + K @ K) / 2 - (10 / 9 * P - I / 9)).max()
    # phi <= 1 on all 4-sets (generic model): max over 4-sets
    out['min phi_C over 4-sets (>=1)'] = min(phi(C, s, N) for N in itertools.combinations(range(10), 4))
    out['min phi_Cp over 5-sets (>=1)'] = min(phi(Cp, s, N) for N in itertools.combinations(range(10), 5))
    out['max phi_Cp over 2-sets (<=1)'] = max(phi(Cp, s, N) for N in itertools.combinations(range(10), 2))
    # forced model: P1 1_N = 0 for N = {0,1,2,3}, N' = {2,3,4,5} (k = 2), N'' = {5,6,7,8} (k with N = 0)
    one = lambda S: np.array([1.0 if i in S else 0.0 for i in range(10)])
    Ns = [(0, 1, 2, 3), (2, 3, 4, 5), (5, 6, 7, 8)]
    m2 = int(rng.integers(1, 6))
    s, P, P1, P2, C, Cp = mixed_model(m2, rng, forced=[one(N) for N in Ns])
    K = P - C; MZ = (np.eye(10) + K) / 2
    w_, U_ = np.linalg.eigh(MZ); MZm1 = U_ @ np.diag(1 / w_) @ U_.conj().T
    etas = []
    e1 = 0
    for N in Ns:
        Nl = list(N); x = np.zeros(10, dtype=complex); x[Nl] = np.linalg.solve(C[np.ix_(Nl, Nl)], s[Nl])
        e1 = max(e1, abs(phi(C, s, N) - 1), np.abs(x[Nl] - 2.5 * s[Nl]).max())
        # triangle-free property: K eta vanishes on N
        e1 = max(e1, np.abs((K @ x)[Nl]).max())
        etas.append(x)
    out['(M-b) phi=1, C_N^-1 s_N = 5/2 s_N, K eta = 0 on N'] = e1
    e2 = 0
    for i in range(3):
        for j in range(i + 1, 3):
            k = len(set(Ns[i]) & set(Ns[j]))
            g = np.vdot(etas[i], MZm1 @ etas[j]); pred = (5 / 8) * 0.1 * (6 * k - 8)  # s_z = 1 scale: eta = s_z C^-1 s_N
            # eta here is C_N^{-1} s_N (s_z = 1), predicted <zeta|zeta'> = (25/4)(1/10) 1_N^*(P+3P1+6P2) 1_N' with s_z=1
            pred = (25 / 4) * 0.1 * (6 * k - 8) / 4 * 4 / 10 * 10 / 4  # simplify below
            pred = (5 / 8) * (6 * k - 8)  # (5/8) s_z s_z' (6k-8) with s_z = s_z' = 1
            e2 = max(e2, abs(g - pred))
    out['(M-d) zeta Gram (5/8)(6k-8)'] = e2
    # Y side: size-2 sets with P1 1_N = 0 and size-5 sets with P2 1_N = 0
    N2a, N2b = (0, 1), (1, 2)
    s, P, P1, P2, C, Cp = mixed_model(int(rng.integers(1, 7)), rng, forced=[one(N2a), one(N2b)])
    K = P - C; Km2 = np.linalg.inv(K @ K)
    ey = []
    e3 = 0
    for N in (N2a, N2b):
        Nl = list(N); x = np.zeros(10, dtype=complex); x[Nl] = np.linalg.solve(Cp[np.ix_(Nl, Nl)], s[Nl])
        e3 = max(e3, abs(phi(Cp, s, N) - 1), np.abs(x[Nl] - 5 * s[Nl]).max(), np.abs(((P - Cp) @ x)[Nl]).max()); ey.append(x)
    k = 1; e3 = max(e3, abs(np.vdot(ey[0], Km2 @ ey[1]) - 2.5 * (9 / 4 * k - 0.5)))
    out['Y size-2: phi=1, eta=5 s s_N, omega Gram (5/2)(9k/4-1/2)'] = e3
    # size-5 sets: need P2 1_N = 0, i.e. 1_N - (5/10)... (I-P)1_N in range P1: build P1 containing (I-P)1_N for two sets
    N5a, N5b = (0, 1, 2, 3, 4), (3, 4, 5, 6, 7)
    sv = np.ones(10) / np.sqrt(10); Pp = np.outer(sv, sv)
    va = (np.eye(10) - Pp) @ one(N5a); vb = (np.eye(10) - Pp) @ one(N5b)
    extra = rng.normal(size=(10, 2)); extra = (np.eye(10) - Pp) @ extra
    Q1, _ = np.linalg.qr(np.column_stack([va, vb, extra])); P1 = Q1 @ Q1.T; P = Pp; P2 = np.eye(10) - P - P1
    C = P1 / 3 + 2 * P2 / 3; Cp = P1 + P2 / 4; K = P - C; Km2 = np.linalg.inv(K @ K)
    e4 = 0; ey = []
    for N in (N5a, N5b):
        Nl = list(N); x = np.zeros(10); x[Nl] = np.linalg.solve(Cp[np.ix_(Nl, Nl)], sv[Nl])
        e4 = max(e4, abs(phi(Cp, sv, N) - 1), np.abs(x[Nl] - 2 * sv[Nl]).max(), np.abs(((P - Cp) @ x)[Nl]).max()); ey.append(x)
    k = 2; e4 = max(e4, abs(ey[0] @ Km2 @ ey[1] - 0.4 * (9 * k - 20)))
    out['Y size-5: phi=1, eta=2 s s_N, omega Gram (2/5)(9k-20)'] = e4
    # size-2 and size-5 together: P1 1_N2 = 0 and P2 1_N5 = 0 -> need (I-P)1_N5 in range(P1) perp 1_N2
    N2, N5 = (0, 1), (2, 3, 4, 5, 6)
    v5 = (np.eye(10) - Pp) @ one(N5); v2 = (np.eye(10) - Pp) @ one(N2)
    # require <v5|v2> = 0?  <(I-P)1_N5|1_N2> = 0 - (5/sqrt10)(2/sqrt10)= -1 != 0 -> P1 1_N2 = 0 and P1 v5 = v5 incompatible
    out['size2+size5 compatibility <(I-P)1_N5, 1_N2> (must be 0 to coexist; = -1)'] = float(v5 @ one(N2))
    return out

if __name__ == "__main__":
    e = 0
    for seed in range(1, 13):
        for (ys, zs) in [(0, 0), (0, 2), (2, 0), (1, 1), (2, 2)]:
            e = max(e, check_dichotomy(seed, ys, zs))
    print("entry 1 dichotomy/subspace identities, 60 synthetic models: worst %.2e" % e)
    worst = {}
    for seed in range(1, 9):
        o = check_mixed(seed)
        for k, v in o.items():
            if 'max' in k: worst[k] = max(worst.get(k, -1e9), v)
            elif 'min' in k: worst[k] = min(worst.get(k, 1e9), v)
            elif 'compat' in k: worst[k] = v
            else: worst[k] = max(worst.get(k, -1e9), abs(v))
    for k, v in worst.items(): print("%-62s %.3e" % (k, v))
