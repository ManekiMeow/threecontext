"""Referee check of KF19 (round7/d19b), independent code.
(A) synthetic d = 19 subspace models (three random 10-dim subspaces containing psi, real and complex, plus
    'degenerate' ones with a common direction of Y' and Z' or with Y' cap Z'^perp != 0):
    - spectrum of N = Y' + Z' - 1/2 on W is {1/2 +- k_j} with k_j the principal cosines of (Y', Z') (incl. k = 0, 1);
    - tr(P_U E^2) = tr(P_U N^2) for random U in X'; Ky Fan tr(P_U N^2) >= Lambda_r for random r-dim U in X';
    - block identity (iii) with my own p_j, m_j (eigenvectors of N); the U'_T trace formula (pure algebra).
(B) projection model of exclusions/03 (E^2 = 1/36 on W, all c = 1/10): (i) for all T of size 0..9 (sampled), (ii).
(C) rlz.py realizations (genuine GHZ, any d): general form of (i):
    sum of the (|X|-1-t) smallest eigenvalues of N^2 on W  <=  (1/4) sum_{X-T} u - |E psi_T|^2/(1-m(T)),
    and the identity tr(P_{U'_T}E^2) = RHS; for 10-event contexts tr(P_U'E^2) = 2c/(1-c).
"""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def onb(M, tol=1e-10):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return U[:, s > tol]

def W_basis(psi):
    d = len(psi)
    return onb(np.eye(d) - np.outer(psi, psi.conj()))

def cosines(Yp, Zp):
    """principal cosines between the column spans of orthonormal Yp, Zp (both 9-dim)"""
    return np.linalg.svd(Yp.conj().T @ Zp, compute_uv=False)

def synth(rng, cplx, kind=0):
    d = 19
    def rnd(*s):
        return rng.standard_normal(s) + (1j * rng.standard_normal(s) if cplx else 0)
    psi = np.zeros(d, dtype=complex); psi[0] = 1
    Wb = W_basis(psi)
    Xp = onb(Wb @ rnd(18, 9)); Yp = onb(Wb @ rnd(18, 9))
    if kind == 0:
        Zp = onb(Wb @ rnd(18, 9))
    elif kind == 1:   # Y' cap Z' contains a direction (block with k = 1)
        Zp = onb(np.column_stack([Yp[:, 0], Wb @ rnd(18, 8)]))
    else:             # Y' cap Z'^perp nonzero: a Y'-direction orthogonal to Z' (block with k = 0)
        y0 = Yp[:, 0]
        R = Wb @ rnd(18, 8); R = R - np.outer(y0, y0.conj()) @ R
        Zp = onb(R)
        Zp = onb(np.column_stack([Zp, (np.eye(d) - Zp @ Zp.conj().T - np.outer(y0, y0.conj())) @ (Wb @ rnd(18))]))
    return psi, Xp, Yp, Zp

def partA(nmod=60, seed=11):
    rng = np.random.default_rng(seed)
    w = dict(spec=0, trUE=0, kf=np.inf, blk=0, UT=0, kfT=np.inf)
    for t in range(nmod):
        kind = t % 3
        psi, Xp, Yp, Zp = synth(rng, cplx=(t % 2 == 1), kind=kind)
        d = 19; P = np.outer(psi, psi.conj()); I = np.eye(d)
        PX = P + Xp @ Xp.conj().T; PY = P + Yp @ Yp.conj().T; PZ = P + Zp @ Zp.conj().T
        E = PX + PY + PZ - 1.5 * I - 1.5 * P
        Ny = Yp @ Yp.conj().T + Zp @ Zp.conj().T - 0.5 * I
        Wb = W_basis(psi); NW = Wb.conj().T @ Ny @ Wb          # N on W (18 x 18)
        ev, evec = np.linalg.eigh(NW)
        k = np.sort(np.clip(cosines(Yp, Zp), 0, 1))
        pred = np.sort(np.concatenate([0.5 + k, 0.5 - k]))
        w['spec'] = max(w['spec'], np.abs(np.sort(ev) - pred).max())
        lam = np.sort((k - 0.5) ** 2)
        evN2 = np.sort(ev ** 2)
        assert np.abs(evN2[:9] - lam).max() < 1e-9
        # random U in X' and Ky Fan
        for r in range(1, 10):
            U = onb(Xp @ (rng.standard_normal((9, r)) + 1j * rng.standard_normal((9, r))))
            PU = U @ U.conj().T
            a1 = np.trace(PU @ E @ E).real; a2 = np.trace(PU @ Ny @ Ny).real
            w['trUE'] = max(w['trUE'], abs(a1 - a2))
            w['kf'] = min(w['kf'], a1 - lam[:r].sum())
        # block identity: eigenvectors of N on W: eigenvalue 1/2 + k (p) and 1/2 - k (m)
        U = onb(Xp @ rng.standard_normal((9, 8)))
        PU = U @ U.conj().T
        V = Wb @ evec
        val = sum(ev[i] ** 2 * (V[:, i].conj() @ PU @ V[:, i]).real for i in range(18))
        w['blk'] = max(w['blk'], abs(val - np.trace(PU @ E @ E).real))
        # U'_T formula with a random orthonormal basis of S_X (events), any T
        Sx = np.column_stack([psi, Xp])
        Q = np.linalg.qr(rng.standard_normal((10, 10)) + (1j * rng.standard_normal((10, 10)) if t % 2 else 0))[0]
        G = Sx @ Q
        sv = G.conj().T @ psi; G = G * (sv / np.abs(sv))[None, :]   # <g|psi> > 0 after this? check
        s = (G.conj().T @ psi)
        s = s.real; c = s ** 2
        for size in range(0, 10):
            T = list(rng.choice(10, size, replace=False))
            notT = [x for x in range(10) if x not in T]
            psiT = G[:, T] @ s[T] if T else np.zeros(d, dtype=complex)
            mT = c[T].sum()
            span = G[:, notT]; psiR = span @ s[notT]
            UT = onb(span - np.outer(psiR, psiR.conj() @ span) / (psiR.conj() @ psiR).real) if len(notT) > 1 else np.zeros((d, 0))
            # UT should have dim 9 - size and be orthogonal to psi
            assert UT.shape[1] == 9 - size, (UT.shape, size)
            assert UT.shape[1] == 0 or np.abs(UT.conj().T @ psi).max() < 1e-10
            lhs = np.trace(UT @ UT.conj().T @ E @ E).real
            rhs = sum(np.linalg.norm(E @ G[:, y]) ** 2 for y in notT) - np.linalg.norm(E @ psiT) ** 2 / (1 - mT)
            w['UT'] = max(w['UT'], abs(lhs - rhs))
            w['kfT'] = min(w['kfT'], rhs - lam[:9 - size].sum())
    return w

def proj_model():
    b = np.array([1.0, 0.0]); g = np.array([1/3, np.sqrt(8)/3]); a = b - g; a /= np.linalg.norm(a)
    d = 19; psi = np.zeros(d); psi[0] = 1
    Q = []
    for line in (a, b, g):
        cols = [psi]
        for j in range(9):
            v = np.zeros(d); v[1 + 2*j:3 + 2*j] = line; cols.append(v)
        Q.append(np.column_stack(cols))
    return psi, Q

def partB(seed=5, ntrial=6):
    rng = np.random.default_rng(seed)
    psi, Q = proj_model(); d = 19; P = np.outer(psi, psi)
    Pis = [q @ q.T for q in Q]; E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    worst = dict(E2=np.abs(E @ E - (np.eye(d) - P)/36).max(), L11=0, ii=0, iT=np.inf, eq=[])
    for trial in range(ntrial):
        for X in range(3):
            Y, Z = [k for k in range(3) if k != X]
            Yp = onb(Pis[Y] - P); Zp = onb(Pis[Z] - P)
            k = np.clip(cosines(Yp, Zp), 0, 1); lam = np.sort((k - 0.5) ** 2)
            # flat basis of S_X: unitary with first column uniform, applied to (psi, e_1..e_9)
            H = rng.standard_normal((10, 10)); H[:, 0] = 1.0
            Uu = np.linalg.qr(H)[0]; Uu = Uu * np.sign(Uu[0, 0])
            G = Q[X] @ Uu.T
            s = G.T @ psi; c = s ** 2
            assert np.allclose(c, 0.1)
            for x in range(10):
                worst['L11'] = max(worst['L11'], abs(np.linalg.norm(E @ G[:, x]) ** 2 - (1 - 9*c[x])/4))
                wv = G[:, x] - s[x]*psi; wv /= np.linalg.norm(wv)
                PU = Pis[X] - P - np.outer(wv, wv)
                tr = np.trace(PU @ E @ E)
                worst['ii'] = max(worst['ii'], abs(tr - 2*c[x]/(1 - c[x])))
                if trial == 0 and x == 0:
                    worst['eq'].append((X, tr - lam[:8].sum()))
            for size in range(0, 10):
                for rep in range(3):
                    T = list(rng.choice(10, size, replace=False))
                    notT = [y for y in range(10) if y not in T]
                    psiT = G[:, T] @ s[T] if T else np.zeros(d)
                    rhs = 0.25*sum(1 - 9*c[y] for y in notT) - np.linalg.norm(E @ psiT)**2/(1 - c[T].sum())
                    worst['iT'] = min(worst['iT'], rhs - lam[:9 - size].sum())
    return worst

def partC():
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
    import rlz
    Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
    rng = np.random.default_rng(2)
    w = dict(id=0, kf=np.inf, ten=0, n10=0, cnt=0, tight=np.inf, L11=0)
    for R in Rs:
        V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj()); I = np.eye(d)
        Pis = [V[:, J] @ V[:, J].conj().T for J in R.I]
        E = sum(Pis) - 1.5*I - 1.5*P
        sv = (V.conj().T @ psi).conj()    # <psi|g_x>
        assert np.abs(sv.imag).max() < 1e-12 and sv.real.min() > -1e-12
        s = sv.real; c = s**2; u = 1 - 9*c
        for x in range(V.shape[1]):
            w['L11'] = max(w['L11'], abs(np.linalg.norm(E @ V[:, x])**2 - u[x]/4))
        Wb = W_basis(psi)
        for kx in range(3):
            Y, Z = [k for k in range(3) if k != kx]
            N = (Pis[Y] - P) + (Pis[Z] - P) - 0.5*I
            evN2 = np.sort(np.linalg.eigvalsh(Wb.conj().T @ N @ N @ Wb))
            X = R.I[kx]; nX = len(X)
            # all T of size <= 2, and random larger ones
            Ts = [[]] + [[x] for x in X] + [list(p) for p in itertools.combinations(X, 2)]
            for size in range(3, nX):
                for rep in range(4):
                    Ts.append(list(rng.choice(X, size, replace=False)))
            for T in Ts:
                mT = c[T].sum() if T else 0.0
                if mT > 1 - 1e-9: continue
                notT = [y for y in X if y not in T]
                psiT = V[:, T] @ s[T] if T else np.zeros(d, dtype=complex)
                rhs = 0.25*u[notT].sum() - np.linalg.norm(E @ psiT)**2/(1 - mT)
                span = V[:, notT]; psiR = span @ s[notT]
                UT = onb(span - np.outer(psiR, psiR.conj() @ span)/(psiR.conj() @ psiR).real) if len(notT) > 1 else np.zeros((d, 0))
                r = UT.shape[1]
                assert r == nX - 1 - len(T)
                lhs_tr = np.trace(UT.conj().T @ E @ E @ UT).real
                w['id'] = max(w['id'], abs(lhs_tr - rhs))
                lamr = evN2[:r].sum()
                w['kf'] = min(w['kf'], rhs - lamr); w['cnt'] += 1
                w['tight'] = min(w['tight'], abs(rhs - lamr))
                if nX == 10 and len(T) == 1:
                    x = T[0]
                    w['ten'] = max(w['ten'], abs(lhs_tr - 2*c[x]/(1 - c[x]))); w['n10'] += 1
    return w, len(Rs)

if __name__ == "__main__":
    wA = partA()
    print("(A) synthetic d=19 models (60; real/complex; generic, k=1 block, k=0 block):")
    print("    spectrum of N on W = {1/2 +- k_j}: max err %.2e" % wA['spec'])
    print("    tr(P_U E^2) = tr(P_U N^2) for U in X': max err %.2e" % wA['trUE'])
    print("    Ky Fan tr(P_U N^2) - Lambda_r >= 0 (random U in X', r = 1..9): min %.3e" % wA['kf'])
    print("    block identity (iii): max err %.2e" % wA['blk'])
    print("    U'_T trace formula (pure algebra, |T| = 0..9): max err %.2e;  rhs - Lambda_{9-t} min %.3e" % (wA['UT'], wA['kfT']))
    wB = partB()
    print("(B) projection model: |E^2 - 1/36 on W| %.1e; Lemma 1.1 err %.1e; (ii) tr = 2c/(1-c) err %.1e;" % (wB['E2'], wB['L11'], wB['ii']))
    print("    (i) all sizes |T| = 0..9 (sampled): min [RHS - Lambda_{9-t}] = %.3e ; Lambda_8 gaps per context: %s" % (wB['iT'], [(X, round(g, 6)) for X, g in wB['eq']]))
    wC, nR = partC()
    print("(C) %d rlz realizations: Lemma 1.1 err %.1e; identity tr(P_{U'_T}E^2) = RHS on %d (context, T) cases: max err %.2e" % (nR, wC['L11'], wC['cnt'], wC['id']))
    print("    general Ky Fan form: min [RHS - sum of r smallest eig of N^2 on W] = %.3e (>= 0); min |gap| = %.2e" % (wC['kf'], wC['tight']))
    print("    10-event contexts, T = {x}: tr(P_U'E^2) = 2c/(1-c): %d events, max err %.2e" % (wC['n10'], wC['ten']))
