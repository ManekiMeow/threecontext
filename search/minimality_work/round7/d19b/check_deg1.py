"""Checks for round7/d19b (degree-one structure in d = 19).
Part 1: synthetic d = 19 subspace models (three generic 10-dim subspaces of C^19 containing psi; real and complex),
        with a 'degree-one' basis choice: g_a in S_A arbitrary, g_b = Pi_B g_a/|Pi_B g_a| completed to an ONB of S_B.
        Tests the purely linear-algebraic steps of DEG1-KF and DEG1-LINE (no GHZ zero pattern needed there).
Part 2: test realizations (rlz.py): the column identity s_y(1 - 3 f_X(y)) = 2 <E psi_{N_X(y)} | g_y> for every event y
        and every other context X (uses the edge formula, i.e. the GHZ structure).
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def onb_with(S, first=None, rng=None):
    """orthonormal basis of span(S) (columns), optionally starting with the unit vector 'first' (in the span)."""
    Q, _ = np.linalg.qr(S)
    if first is None:
        return Q
    if rng is not None:  # random rotation of the span, so that no completion vector lies in span(first, psi)
        R = np.linalg.qr(rng.standard_normal((Q.shape[1], Q.shape[1])) + 1j * rng.standard_normal((Q.shape[1], Q.shape[1])))[0]
        Q = Q @ R
    M = np.column_stack([first, Q])
    Q2, _ = np.linalg.qr(M)
    Q2 = Q2[:, :Q.shape[1]]
    Q2[:, 0] = first  # QR may flip phase
    return Q2

def rephase(V, psi):
    ov = V.conj().T @ psi
    ph = np.where(np.abs(ov) > 1e-15, ov / np.maximum(np.abs(ov), 1e-300), 1.0)
    return V * ph[None, :]

def model(rng, cplx):
    d = 19
    def rnd(*s):
        return rng.standard_normal(s) + (1j * rng.standard_normal(s) if cplx else 0)
    psi = np.zeros(d, dtype=complex); psi[0] = 1
    subs = []
    for k in range(3):
        X = rnd(d, 9); X[0, :] = 0  # 9 directions orthogonal to psi
        S = np.column_stack([psi, X])
        subs.append(np.linalg.qr(S)[0])
    QA, QB, QC = subs
    PiA, PiB, PiC = (Q @ Q.conj().T for Q in subs)
    # degree-one basis choice
    ga = QA @ rnd(10); ga /= np.linalg.norm(ga)
    if abs(ga.conj() @ psi) < 1e-3:
        ga = ga + 0.3 * psi; ga /= np.linalg.norm(ga)
    gb = PiB @ ga; gb /= np.linalg.norm(gb)
    VA = rephase(onb_with(QA, ga, rng), psi); VB = rephase(onb_with(QB, gb, rng), psi); VC = rephase(QC, psi)
    return psi, (VA, VB, VC), (PiA, PiB, PiC)

def blocks(Q1, Q2, psi):
    """principal blocks of X' = S_1 - psi, Y' = S_2 - psi (d = 19: nine blocks). returns k_j, p_j, m_j."""
    d = len(psi); P = np.outer(psi, psi.conj()); W = np.eye(d) - P
    X1 = np.linalg.svd(W @ Q1)[0][:, :9]; X2 = np.linalg.svd(W @ Q2)[0][:, :9]
    U, s, Vh = np.linalg.svd(X1.conj().T @ X2)
    u = X1 @ U; v = X2 @ Vh.conj().T
    p = (u + v) / np.sqrt(2 * (1 + s)); m = (u - v) / np.sqrt(2 * (1 - s))
    return s, p, m

def part1(nmod=40, seed=1):
    rng = np.random.default_rng(seed)
    worst = dict(kf_gap=np.inf, id_c=0, dec=0, sumv=0, T=0, e83=0, psiM=0)
    for t in range(nmod):
        psi, (VA, VB, VC), (PiA, PiB, PiC) = model(rng, cplx=(t % 2 == 1))
        d = len(psi); P = np.outer(psi, psi.conj())
        F = PiA + PiB + PiC; E = F - 1.5 * np.eye(d) - 1.5 * P
        s = lambda g: (g.conj() @ psi).real
        ga = VA[:, 0]; ca = s(ga) ** 2; sa = s(ga)
        # degree one by construction: <g_a|g_y> = 0 for y != b
        assert np.abs(VB[:, 1:].conj().T @ ga).max() < 1e-12
        wa = ga - sa * psi; wh = wa / np.linalg.norm(wa)
        Ap = PiA - P
        PU = Ap - np.outer(wh, wh.conj())          # projector onto U' = A' cap w_a^perp (8-dim)
        assert abs(np.trace(PU).real - 8) < 1e-10
        trUE2 = np.trace(PU @ E @ E).real
        # Ky Fan with the (B, C) blocks
        k, p, m = blocks(VB, VC, psi)
        dev = np.sort((k - 0.5) ** 2)
        worst['kf_gap'] = min(worst['kf_gap'], trUE2 - dev[:8].sum())
        pi_ = np.array([(p[:, j].conj() @ PU @ p[:, j]).real for j in range(9)])
        nu_ = np.array([(m[:, j].conj() @ PU @ m[:, j]).real for j in range(9)])
        idc = ((0.5 + k) ** 2 * pi_ + (0.5 - k) ** 2 * nu_).sum() - trUE2
        worst['id_c'] = max(worst['id_c'], abs(idc))
        # decomposition E g_x = -(s_a s_x/(1-c_a)) E g_a + E P_U' g_x, x in A9
        Ega = E @ ga; sumv = 0
        for x in range(1, 10):
            gx = VA[:, x]; sx = s(gx)
            vx = PU @ gx
            r = E @ gx - (-(sa * sx / (1 - ca)) * Ega + E @ vx)
            worst['dec'] = max(worst['dec'], np.abs(r).max())
            sumv += np.linalg.norm(E @ vx) ** 2
            # Prop 3.72(a) algebra: T_ax = <Eg_a|Eg_x> + (9/4) s_a s_x
            T = ga.conj() @ (PiB @ PiC + PiC @ PiB) @ gx
            worst['T'] = max(worst['T'], abs(T - (Ega.conj() @ (E @ gx) + 2.25 * sa * sx)))
        worst['sumv'] = max(worst['sumv'], abs(sumv - trUE2))
        # Prop 3.83(e) general form: tr(P_U' E^2) = sum_{x != a} |E g_x|^2 - c_a |E g_a|^2/(1-c_a)
        e83 = sum(np.linalg.norm(E @ VA[:, x]) ** 2 for x in range(1, 10)) - ca * np.linalg.norm(Ega) ** 2 / (1 - ca)
        worst['e83'] = max(worst['e83'], abs(e83 - trUE2))
        # E psi_M decomposition for M = {1,2,3}
        M = [1, 2, 3]; psiM = sum(s(VA[:, x]) * VA[:, x] for x in M); mM = sum(s(VA[:, x]) ** 2 for x in M)
        r = E @ psiM - (-(sa * mM / (1 - ca)) * Ega + E @ (PU @ psiM))
        worst['psiM'] = max(worst['psiM'], np.abs(r).max())
        nP = np.linalg.norm(PU @ psiM) ** 2 - (mM - mM ** 2 / (1 - ca))
        worst['psiM'] = max(worst['psiM'], abs(nP))
    return worst

def part2():
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
    import rlz
    Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
    worst = 0; cnt = 0
    for R in Rs:
        V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
        Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
        E = sum(Pis) - 1.5 * np.eye(d) - 1.5 * P
        G = V.conj().T @ V; sv = (V.conj().T @ psi)
        for ky in range(3):
            for kx in range(3):
                if kx == ky: continue
                for y in R.I[ky]:
                    N = [x for x in R.I[kx] if abs(G[x, y]) > 1e-9]
                    f = sum(abs(sv[x]) ** 2 for x in N)
                    psiN = V[:, N] @ sv[N].conj() if N else np.zeros(d)
                    # psi_N = sum_x s_x g_x with s_x = <g_x|psi> (real >= 0 after rephasing; use conj for safety)
                    lhs = np.conj(sv[y]) * (1 - 3 * f)
                    rhs = 2 * ((E @ psiN).conj() @ V[:, y])
                    worst = max(worst, abs(lhs - rhs)); cnt += 1
    return worst, cnt, len(Rs)

if __name__ == "__main__":
    w = part1()
    print("PART 1 (40 synthetic d=19 models, 20 real / 20 complex):")
    print("  min [tr(P_U' E^2) - sum of 8 smallest (k_j-1/2)^2] = %.3e  (Ky Fan, must be >= 0)" % w['kf_gap'])
    print("  block identity tr(P_U'E^2) = sum (1/2+k)^2 pi' + (1/2-k)^2 nu' : max err %.2e" % w['id_c'])
    print("  E g_x decomposition: max err %.2e;  sum |E v_x|^2 = tr(P_U'E^2): %.2e" % (w['dec'], w['sumv']))
    print("  T_ax = <Eg_a|Eg_x> + 9/4 s_a s_x: %.2e;  Prop 3.83(e) general form: %.2e" % (w['T'], w['e83']))
    print("  E psi_M decomposition and |P_U' psi_M|^2 = m - m^2/(1-c_a): %.2e" % w['psiM'])
    wr, cnt, nR = part2()
    print("PART 2: column identity s_y(1-3f_X(y)) = 2<E psi_N|g_y> on %d (event, context) pairs of %d test realizations: max err %.2e" % (cnt, nR, wr))
