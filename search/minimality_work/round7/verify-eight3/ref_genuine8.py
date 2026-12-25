r"""Referee (round7 verify-eight3): own checks of the eight3 identities on GENUINE GHZ realizations.
Sources: (i) round3/verify-d20/rlz.py (base, extra incl. degenerate, split realizations; chi = 0 there);
(ii) round6/verify-connect8/s2_tw.py twisted splits (chi != 0), seed from argv.
For every 10-event context A with rank-one E on S_A and kappa_X = 0 (eight planes), X in the other two contexts.
N(a), N(x) from |G| > 1e-9.  Everything recomputed from V, psi, ctx with own code."""
import os, sys, io, contextlib, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
W = {}; INFO = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def cnt(k, n=1): INFO[k] = INFO.get(k, 0) + n
TOL = 1e-9
def test(V, psi, ctx, tag):
    d = V.shape[0]; n = V.shape[1]
    I = [[i for i in range(n) if ctx[i] == m] for m in range(3)]
    s = (psi.conj() @ V); s = s.real; c = s * s; u = 1 - 9 * c
    G = V.conj().T @ V; adj = abs(G) > TOL; np.fill_diagonal(adj, False)
    Pi = [V[:, J] @ V[:, J].conj().T for J in I]; P = np.outer(psi, psi.conj())
    E = Pi[0] + Pi[1] + Pi[2] - 1.5 * np.eye(d) - 1.5 * P
    done = 0
    for ia in range(3):
        A = I[ia]
        if len(A) != 10: continue
        if c[A].min() < 1e-12: cnt("skip: A has probability-0 event"); continue
        VA = V[:, A]; sv = np.linalg.svd(E @ VA, compute_uv=False)
        if (sv > 1e-8).sum() != 1: cnt("skip: rank of E on S_A != 1"); continue
        _, _, Vh = np.linalg.svd(E @ VA); l = VA @ Vh[0].conj(); l /= np.linalg.norm(l)
        h = E @ l; lam = l.conj() @ VA; sA = s[A]; uA = u[A]; cA = c[A]
        PU = Pi[ia] - P - np.outer(l, l.conj())
        others = [k for k in range(3) if k != ia]
        kap = max(np.linalg.norm(PU @ (Pi[k] - Pi[3 - ia - k]) @ l) for k in others)
        if kap > 1e-8: cnt("skip: seven planes (kappa != 0)"); continue
        cnt("eight-plane rank-one 10-contexts"); y = np.vstack([3 * sA, lam])
        rec("frame y", abs(y @ y.conj().T - np.diag([9, 1])).max())
        nrig = int((uA < 1e-12).sum())
        for ix in others:
            X = I[ix]; ixp = 3 - ia - ix; Xp = I[ixp]; VX = V[:, X]; k = len(X)
            nu = np.linalg.norm(Pi[ix] @ l) ** 2
            w = Pi[ix] @ Pi[ixp] @ l; chi = 2 * np.linalg.norm(w)
            xh2 = w / np.linalg.norm(w) if chi > 1e-12 else None
            xh1 = Pi[ix] @ l / np.sqrt(nu) if nu > 1e-12 else None
            phi = (2 * Pi[ix] @ h).conj() @ VX; sX = s[X]; cX = c[X]; uX = u[X]
            om = (abs(phi) ** 2).sum()
            rec("omega = nu + chi^2", abs(om - nu - chi ** 2))
            ax = xh1.conj() @ VX if xh1 is not None else np.zeros(k)
            bx = xh2.conj() @ VX if xh2 is not None else np.zeros(k)
            M = 3 * np.outer(sA, sX) + np.outer(lam.conj(), phi)
            GA = G[np.ix_(A, X)]; K = VA.conj().T @ Pi[ixp] @ VX; Nb = adj[np.ix_(A, X)]
            rec("G o K = 0", abs(GA * K).max())
            rec("G + 2K = M", abs(GA + 2 * K - M).max())
            eps = np.where(Nb, 1., -1.); N = eps * M
            rec("N = G - 2K = eps o M", abs(N - (GA - 2 * K)).max())
            rec("NN^* = I - (1-om) conj(lam) lam^T", abs(N @ N.conj().T - np.eye(10) + (1 - om) * np.outer(lam.conj(), lam)).max())
            PXl = Pi[ix] @ PU; Q, _ = np.linalg.qr(PXl @ np.linalg.svd(PXl)[0][:, :8]); Q = Q[:, :8]
            PXR = Pi[ix] - P - Q @ Q.conj().T
            rec("rank P_XR = |X| - 9", abs(np.trace(PXR).real - (k - 9)))
            phip = 2 * (l.conj() @ VX) - phi
            rec("N^*N = I - P_XR + conj(phi') phi'^T", abs(N.conj().T @ N - (np.eye(k) - VX.conj().T @ PXR @ VX + np.outer(phip.conj(), phip))).max())
            ev = np.sort(np.linalg.eigvalsh(N.conj().T @ N)); rec("spec N^*N", abs(ev - np.sort(np.r_[np.zeros(k - 10), om, np.ones(9)])).max())
            if xh1 is not None and xh2 is not None:
                rec("phi' = sqrt(nu) a - chi b", abs(phip - (np.sqrt(nu) * ax - chi * bx)).max())
            # u formula (general |X|): 1-9c = ||P_XR g||^2 + |phi|^2 - |phi'|^2
            rec("u-formula from |N|=|M|", abs(uX - (np.einsum('ij,ji->i', VX.conj().T @ PXR, VX).real + abs(phi) ** 2 - abs(phip) ** 2)).max())
            rec("C8-F |phi_x|^2 - u_x <= 0", (abs(phi) ** 2 - uX).max())
            phiA = 2 * (h.conj() @ VA); rec("C8-F on A-events <= 0", (abs(phiA) ** 2 - uA).max())
            xt = np.vstack([sX, phi])
            for i in range(10):
                Na = Nb[i]; na = int(Na.sum()); ra = lam[i] / sA[i]
                Xi = xt[:, Na] @ xt[:, Na].conj().T
                rec("(R) on N(a)", abs(Xi @ y[:, i] - np.array([1 / 3, nu]) * y[:, i]).max())
                mN = cX[Na].sum(); QN = (abs(phi[Na]) ** 2).sum(); FN = (sX[Na] * phi[Na]).sum()
                rec("PRIOR-R F_N = -(Q_N-nu) r_a/3", abs(FN + (QN - nu) * ra / 3))
                rec("DEG m_N-1/3 = (Q_N-nu)u_a/(9c_a)", abs(mN - 1 / 3 - (QN - nu) * uA[i] / (9 * cA[i])))
                cnt("min |N_X(a)| = %d" % na) if na <= 2 else None
                if uA[i] < 1e-12:
                    rec("DEG(i) rigid: |m_N - 1/3|", abs(mN - 1 / 3))
                    if cX.max() < 1 / 9 - 1e-12: rec("DEG(i) rigid, X w/o rigid: 4 - |N| <= 0", 4 - na)
                if na == 3: rec("DEG(ii) |N|=3: Q_N - nu < 0", QN - nu); rec("DEG(ii) |N|=3: -u_a < 0", -uA[i])
                if na == 2: rec("TWO-A |N|=2: c_a - 1/12 <= 0", cA[i] - 1 / 12)
                tr = (cX * (3 + ra * np.conj(phi / sX))).real
                rec("TWO-A per-term bound <= 0", (tr - (1 + np.sqrt(1 + abs(ra) ** 2)) / 6).max())
                for j in range(10):
                    if j == i: continue
                    rhs = np.vdot(y[:, i], y[:, j])
                    one = Na & ~Nb[j]; sym = Na ^ Nb[j]; Cc = Na & Nb[j]; Oc = ~Na & ~Nb[j]
                    pr = M[i] * M[j].conj()
                    rec("(3P)", abs(pr[one].sum() - rhs / 4)); rec("(SA)", abs(pr[sym].sum() - rhs / 2))
                    rec("(T2)", abs(pr[Cc].sum() - y[:, i].conj() @ np.diag([1 / 12, nu - .25]) @ y[:, j]))
                    rec("(O)", abs(pr[Oc].sum() - y[:, i].conj() @ np.diag([5 / 12, om - nu - .25]) @ y[:, j]))
                    if not one.any():
                        cnt("nested pairs (N(a) in N(a'))"); rec("nested: |y_a^* y_a'|", abs(rhs)); rec("nested: |u_a+u_a'-1|", abs(uA[i] + uA[j] - 1))
                        rec("nested: 8 - #rigid in A (must be 0)", 8 - nrig)
            for j in range(k):
                Nx = Nb[:, j]; nx = int(Nx.sum()); Ux = uA[Nx].sum()
                Lam = y[:, Nx] @ y[:, Nx].conj().T
                rec("(C) on N(x)", abs(Lam @ xt[:, j] - np.array([3 * sX[j], l.conj() @ VX[:, j]])).max())
                lhs = cX[j] * (nx - 3 - Ux) + (1 - Ux) * abs(phi[j]) ** 2; rhs = chi * phi[j] * np.conj(bx[j])
                rec("column identity", abs(lhs - rhs)); rec("column rhs real: |Im|", abs(rhs.imag))
                if nx >= 4 and Ux < 1 - 1e-9:
                    cnt("IRR applicable events")
                    rec("IRR |phi|(1-U) - chi|b| < 0", abs(phi[j]) * (1 - Ux) - chi * abs(bx[j]))
                    rec("IRR 4c(1-U)^2 - 4c(n-3-U)(1-U) <= 0", 4 * cX[j] * (1 - Ux) ** 2 - 4 * cX[j] * (nx - 3 - Ux) * (1 - Ux))
                    rec("IRR 4c(n-3-U)(1-U) - chi^2|b|^2 <= 0", 4 * cX[j] * (nx - 3 - Ux) * (1 - Ux) - chi ** 2 * abs(bx[j]) ** 2)
                # FK(b) analogue: rows N_A(x) of G_AX' independent (rank 10) -> |N_A(x)| + |N_X'(x)| <= |X'|
                GAXp = G[np.ix_(A, Xp)]
                if np.linalg.svd(GAXp, compute_uv=False).min() > 1e-9:
                    nxp = int(adj[X[j]][Xp].sum()); rec("FK(b) |N_A(x)|+|N_X'(x)| - |X'| <= 0", nx + nxp - len(Xp))
            rec("G_AX conj(b) = 0", abs(GA @ bx.conj()).max())
            done += 1
        # YZRANK formula (general sizes)
        Yc, Zc = others; VY = V[:, I[Yc]]; VZ = V[:, I[Zc]]
        def PR(ix):
            PXl = Pi[ix] @ PU; Q = np.linalg.svd(PXl)[0][:, :8]; return Pi[ix] - P - Q @ Q.conj().T
        GYZ = VY.conj().T @ VZ; KYZ = VY.conj().T @ Pi[ia] @ VZ
        rhs = 3 * np.outer(s[I[Yc]], s[I[Zc]]) + (PR(Yc) @ VY).conj().T @ (np.eye(d) + 2 * np.outer(l, l.conj())) @ (PR(Zc) @ VZ)
        rec("YZRANK formula", abs(GYZ + 2 * KYZ - rhs).max())
        rec("G_YZ o K^YZ = 0", abs(GYZ * KYZ).max())
    return done
pairs = 0
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round3/verify-d20")
with contextlib.redirect_stdout(io.StringIO()):
    import rlz
    RS = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
    H = rlz.h33(); RS += [rlz.degenerate(H, H.I[0][0], 1), rlz.degenerate(H, H.I[1][0], 0), rlz.degenerate(rlz.split(H, H.I[0][0]), H.I[2][0], 0)]
for R in RS:
    pairs += test(R.V, R.psi, list(R.ctx), R.name)
print("rlz realizations:", len(RS), " eight-plane (A,X) pairs:", pairs)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 21; T = int(sys.argv[2]) if len(sys.argv) > 2 else 30
D8 = "/home/user/threecontext/search/minimality_work/round6/verify-connect8"; sys.path.insert(0, D8)
argv = sys.argv; sys.argv = [os.path.join(D8, "s2_tw.py"), str(seed), "1"]
with contextlib.redirect_stdout(io.StringIO()):
    import s2_tw as tw
sys.argv = argv; rng = tw.rng; p2 = 0; made = 0
for t in range(T):
    real = rng.random() < .35; mode = t % 3; LB, LC = tw.I0[1], tw.I0[2]
    if mode == 0:
        SB = sorted(rng.permutation(LB)[:rng.integers(1, 7)]); SC = sorted(rng.permutation(LC)[:rng.integers(1, 7)]); eX = None
    elif mode == 1:
        cc = int(rng.choice(tw.NC)); SC = [cc]; SB = [b for b in LB if tw.adjH[b, cc]]; b = int(rng.choice(tw.NB)); SB = sorted(set(SB + [b]))
        SC = sorted(set(SC + [z for z in LC if tw.adjH[b, z]])); eX = None
    else:
        eX = int(rng.integers(1, 3)); full4 = tw.NB if eX == 1 else tw.NC
        other = list(rng.permutation(LC if eX == 1 else LB)[:rng.integers(0, 6)]); extra = list(rng.permutation(LB if eX == 1 else LC)[:rng.integers(0, 3)])
        S1 = sorted(set(full4 + extra)); SB, SC = (S1, sorted(other)) if eX == 1 else (sorted(other), S1)
    o = tw.build(SB, SC, real, eX, full=rng.random() < .3)
    if o is None: continue
    made += 1; p2 += test(*o, "tw")
print("twisted splits:", made, " eight-plane (A,X) pairs:", p2)
for kk, v in INFO.items(): print("  [count] %-50s %d" % (kk, v))
for kk, v in W.items(): print("  %-55s max %.2e (%d)" % (kk, v[0], v[1]))
