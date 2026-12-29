"""Referee checks for seven3 (independent code; only rlz.py / pair_intersection.py are shared with the attack).
Part 1 (test realizations of round3/verify-d20/rlz.py, incl. splits and degenerate splits):
  CD with random real symmetric AND complex Hermitian V on D-edges (signed entries), CD-RATIO, the general COV chain
  tr|Y| >= (3/4)(1 - cmax - kappa)/(cmax + kappa), ZB identity, DD identity.
Part 2 (synthetic seven-plane subspace models): R reduces E, E = 0 on psi + planes, E g_a = E zeta_a,
  3 s_a s_x + 2<E g_a|g_x> = s_a rho_a^* phi_x, <g_a|Pi_X|g_b> = delta/4 + s_a s_b rho_a^* H' rho_b, tr|Y^W_X| = theta(W_R, X_R).
Part 3 (exact-trine pair models and PRIV algebra)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
import warnings; warnings.filterwarnings("ignore")
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
rng = np.random.default_rng(20261225)

def trnorm(M):
    return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()

# ---------------- Part 1 ----------------
RS = [fix_phases(R) for R in base_realizations() + extra_realizations() + split_realizations()]
print("realizations:", len(RS))
st = dict(pairs=0, dpairs=0, ys=0., dedge=0., cd=9., cdr=9., chain=9., zb_id=0., zb_vv=0., zb_slack=9., zbn=0,
          dd=0., ddn=0, eq=[])
for R in RS:
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    s_all = np.real(R.V.conj().T @ R.psi)            # real after fix_phases
    for w in range(3):
        W = [a for a in R.I[w]]
        if R.c[W].min() < 1e-12: continue
        c = R.c[W]; s = np.sqrt(c); n = len(W)
        assert np.abs(s_all[W] - s).max() < 1e-12
        for x in range(3):
            if x == w: continue
            X = list(R.I[x]); z = 3 - w - x
            O = G[np.ix_(W, X)]
            Y = O @ O.conj().T - np.eye(n) / 4 - .75 * np.outer(s, s)
            tY = trnorm(Y)
            A = adj[np.ix_(W, X)].astype(int)
            D = (A @ A.T == 0); np.fill_diagonal(D, False)
            cov = ~D & ~np.eye(n, dtype=bool)
            st['pairs'] += 1; st['ys'] = max(st['ys'], np.abs(Y @ s).max())
            if D.any():
                st['dpairs'] += 1
                st['dedge'] = max(st['dedge'], np.abs(Y[D] + .75 * np.outer(s, s)[D]).max())
                P = np.eye(n) - np.outer(s, s)
                iu = np.argwhere(np.triu(D))
                for t in range(40):
                    Vr = np.zeros((n, n), complex)
                    for (a, b) in iu:
                        v = rng.normal() + (1j * rng.normal() if t % 3 == 2 else 0) + (0.7 if t % 2 else 0)
                        Vr[a, b] = v; Vr[b, a] = np.conj(v)
                    if t == 0: Vr = np.outer(s, s) * D
                    num = .75 * np.real(s @ Vr @ s); den = np.abs(np.linalg.eigvalsh(P @ Vr @ P)).max()
                    if den > 1e-12:
                        st['cd'] = min(st['cd'], tY - abs(num) / den)
                        if t == 0 and abs(tY - num / den) < 1e-9: st['eq'].append((R.name[:30], n, len(X), round(tY, 4)))
                numr = sum(c[a] * c[D[a]].sum() for a in range(n)); denr = max(c[a] + c[cov[a]].sum() for a in range(n))
                st['cdr'] = min(st['cdr'], tY - .75 * numr / denr)
            kap = max(c[cov[a]].sum() for a in range(n)); cm = c.max()
            if 1 - cm - kap > 0:
                st['chain'] = min(st['chain'], tY - .75 * (1 - cm - kap) / (cm + kap))
            # ZB: for each z with N_X(z) nonempty
            sX = np.sqrt(R.c[X]); YX = O.conj().T @ O - np.eye(len(X)) / 4 - .75 * np.outer(sX, sX)
            V = 2 * O - 2 * np.outer(s, sX)
            st['zb_vv'] = max(st['zb_vv'], np.abs(V.conj().T @ V - (np.eye(len(X)) - np.outer(sX, sX) + 4 * YX)).max())
            for zz in R.I[z]:
                Pm = adj[zz, W]; Qm = adj[zz, X]
                if not Qm.any() or R.c[X][Qm].min() < 1e-14: continue
                y = np.where(Qm, sX, 0); y = y / np.linalg.norm(y)
                cP = c[Pm].sum(); cQ = R.c[X][Qm].sum()
                Vy = V @ y; rest = np.linalg.norm(Vy[~Pm]) ** 2
                lhs = 4 * cP * cQ + cQ; rhs = 1 + 4 * np.real(y.conj() @ YX @ y)
                st['zb_id'] = max(st['zb_id'], abs(lhs - (rhs - rest))); st['zb_slack'] = min(st['zb_slack'], rhs - lhs)
                st['zbn'] += 1
        # DD on context w: pairs without common neighbour in both other contexts
        Ew = R.V[:, W].conj().T @ R.E @ R.V[:, W]
        others = [k for k in range(3) if k != w]
        cn = sum(adj[np.ix_(W, list(R.I[k]))].astype(int) @ adj[np.ix_(W, list(R.I[k]))].astype(int).T for k in others)
        for a in range(n):
            for b in range(n):
                if a != b and cn[a, b] == 0:
                    st['dd'] = max(st['dd'], abs(Ew[a, b] + 1.5 * s[a] * s[b])); st['ddn'] += 1
print("P1 ordered pairs %d (with D-edges %d); max|Ys| %.1e; max D-edge err %.1e" % (st['pairs'], st['dpairs'], st['ys'], st['dedge']))
print("P1 CD min slack (40 V per pair, signed real and complex Hermitian) %.2e;  CD-RATIO min slack %.2e" % (st['cd'], st['cdr']))
print("P1 general COV chain tr|Y| - (3/4)(1-cmax-kappa)/(cmax+kappa), min %.3e" % st['chain'])
print("P1 equality cases of CD (V = ss^T o A_D):", len(st['eq']), st['eq'][:4])
print("P1 ZB: triples %d, V*V err %.1e, identity err %.1e, min slack %.4f" % (st['zbn'], st['zb_vv'], st['zb_id'], st['zb_slack']))
print("P1 DD: ordered pairs %d, err %.1e" % (st['ddn'], st['dd']))

# ---------------- Part 2: seven-plane subspace models ----------------
def orth(M):
    q, r = np.linalg.qr(M); return q

def seven_model(xC, m, cplx=True):
    """psi = e0; planes T_k = span(e_{2k-1}, e_{2k}); R = last m coordinates; A_R, B_R dim 2, C_R dim xC-8."""
    d = 15 + m
    def rnd(k):
        M = rng.normal(size=(m, k)) + (1j * rng.normal(size=(m, k)) if cplx else 0)
        return orth(M)
    tri = {0: np.array([1, 0]), 1: np.array([.5, np.sqrt(3) / 2]), 2: np.array([.5, -np.sqrt(3) / 2])}
    tails = [rnd(2), rnd(2), rnd(xC - 8)]
    bases = []
    for k in range(3):
        cols = [np.eye(d)[:, 0]]
        for p in range(7):
            v = np.zeros(d); v[1 + 2 * p:3 + 2 * p] = tri[k]; cols.append(v)
        T = np.zeros((d, tails[k].shape[1]), complex); T[15:, :] = tails[k]
        Bk = np.column_stack([np.array(cols, complex).T, T])
        bases.append(Bk)
    return d, bases, tails

worst = dict(red=0., e0=0., ez=0., edge=0., gram=0., theta=0.)
for trial in range(60):
    xC = [10, 11, 12][trial % 3]; m = [6, 7, 8, 9][trial % 4] if xC - 8 + 4 <= [6, 7, 8, 9][trial % 4] else 8
    d, bases, tails = seven_model(xC, m, cplx=(trial % 2 == 0))
    psi = np.eye(d)[:, 0].astype(complex)
    Pi = [B @ B.conj().T for B in bases]; Pp = np.outer(psi, psi.conj())
    E = sum(Pi) - 1.5 * np.eye(d) - 1.5 * Pp
    PR = np.zeros((d, d)); PR[15:, 15:] = np.eye(m)
    worst['red'] = max(worst['red'], np.abs(PR @ E - E @ PR).max())
    worst['e0'] = max(worst['e0'], np.abs(E[:, :15]).max())
    for w in range(3):
        if bases[w].shape[1] != 10: continue
        WR = np.zeros((d, 2), complex); WR[15:, :] = tails[w]           # orthonormal basis of W_R
        # random orthonormal basis of S_W with real positive psi-overlaps
        U = orth(rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10)))
        g = bases[w] @ U; ov = g.conj().T @ psi; g = g * (ov / np.abs(ov))[None, :]
        sW = np.real(g.conj().T @ psi)
        zeta = WR @ (WR.conj().T @ g)
        worst['ez'] = max(worst['ez'], np.abs(E @ g - E @ zeta).max())
        rho = np.vstack([np.ones(10), (WR.conj().T @ zeta) / sW[None, :]])           # 3 x 10
        for x in range(3):
            if x == w: continue
            nX = bases[x].shape[1]
            Ux = orth(rng.normal(size=(nX, nX)) + 1j * rng.normal(size=(nX, nX)))
            gx = bases[x] @ Ux; ov = gx.conj().T @ psi; gx = gx * (ov / np.abs(ov))[None, :]
            sX = np.real(gx.conj().T @ psi)
            phi = np.vstack([3 * sX[None, :], 2 * WR.conj().T @ (E @ gx)])          # 3 x nX
            lhs = 3 * np.outer(sW, sX) + 2 * (E @ g).conj().T @ gx
            rhs = sW[:, None] * (rho.conj().T @ phi)
            worst['edge'] = max(worst['edge'], np.abs(lhs - rhs).max())
            H = WR.conj().T @ Pi[x] @ WR - np.eye(2) / 4
            Hp = np.zeros((3, 3), complex); Hp[0, 0] = .75; Hp[1:, 1:] = H
            gram = g.conj().T @ Pi[x] @ g
            pred = np.eye(10) / 4 + np.outer(sW, sW) * (rho.conj().T @ Hp @ rho)
            worst['gram'] = max(worst['gram'], np.abs(gram - pred).max())
            Yop = Pi[w] @ Pi[x] @ Pi[w] - Pi[w] / 4 - .75 * Pp
            XR = np.zeros((d, tails[x].shape[1]), complex); XR[15:, :] = tails[x]
            th = trnorm(tails[w].conj().T @ (tails[x] @ tails[x].conj().T) @ tails[w] - np.eye(2) / 4)
            worst['theta'] = max(worst['theta'], abs(trnorm(Yop) - th))
print("P2 seven-plane models: [R reduces E] %.1e  [E on psi+planes] %.1e  [E g_a = E zeta_a] %.1e" % (worst['red'], worst['e0'], worst['ez']))
print("P2 3s_a s_x + 2<Eg_a|g_x> = s_a rho_a^* phi_x : %.1e ;  Gram form: %.1e ;  tr|Y^W_X| = theta(W_R,X_R): %.1e" % (worst['edge'], worst['gram'], worst['theta']))

# ---------------- Part 3: exact-trine pair and PRIV algebra ----------------
# exact-trine pair of subspaces: S_W = span(psi, u_1..u_9), S_X = span(psi, v_1..v_9), <u_j|v_j> = 1/2
err3 = 0.
for trial in range(20):
    d = 1 + 18 + 3
    Q = orth(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
    psi = Q[:, 0]; u = Q[:, 1:10]; e = Q[:, 10:19]
    v = .5 * u + (np.sqrt(3) / 2) * e
    SW = np.column_stack([psi, u]); SX = np.column_stack([psi, v])
    g = SW @ orth(rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10))); ov = g.conj().T @ psi; g = g * (ov / np.abs(ov))
    gx = SX @ orth(rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10))); ov = gx.conj().T @ psi; gx = gx * (ov / np.abs(ov))
    sW = np.real(g.conj().T @ psi); sX = np.real(gx.conj().T @ psi); O = g.conj().T @ gx
    err3 = max(err3, np.abs(O @ O.conj().T - np.eye(10) / 4 - .75 * np.outer(sW, sW)).max(),
               np.abs(O.conj().T @ O - np.eye(10) / 4 - .75 * np.outer(sX, sX)).max(),
               np.abs(O @ sX - sW).max())
    Ux = 2 * O - np.outer(sW, sX)
    err3 = max(err3, np.abs(Ux.conj().T @ Ux - np.eye(10)).max())
print("P3 exact-trine pair models: OO* = I/4 + (3/4)ss^T, O*O likewise, O s_X = s_W, U = 2O - s_W s_X^T unitary: %.1e" % err3)
# PRIV(iv): w^* G_N^{-1} w = 1 - 9c_x(1-c(N))/(1+3c(N)) given |w|^2 = 1/4 + 3c_x/4, s_N^T w = s_x
e4 = 0.
for t in range(200):
    k = rng.integers(1, 10); cN = rng.uniform(.05, .95, size=k); cN = cN / cN.sum() * rng.uniform(.1, .99)
    sN = np.sqrt(cN); cx = rng.uniform(.001, 1 / 9); sx = np.sqrt(cx)
    # w with s_N^T w = s_x and |w|^2 = 1/4 + 3cx/4 (feasible if c_x/c(N) <= |w|^2)
    nn = 1 / 4 + .75 * cx
    if cx / cN.sum() > nn: continue
    w0 = sN * sx / cN.sum(); perp = rng.normal(size=k) + 1j * rng.normal(size=k); perp -= sN * (sN @ perp) / cN.sum()
    if k > 1: w = w0 + perp / np.linalg.norm(perp) * np.sqrt(nn - np.linalg.norm(w0) ** 2)
    else:
        if abs(np.linalg.norm(w0) ** 2 - nn) > 1e-12: continue
        w = w0
    GN = np.eye(k) / 4 + .75 * np.outer(sN, sN)
    val = np.real(w.conj() @ np.linalg.solve(GN, w)); pred = 1 - 9 * cx * (1 - cN.sum()) / (1 + 3 * cN.sum())
    e4 = max(e4, abs(val - pred))
print("P3 PRIV(iv) formula err %.1e" % e4)
# PRIV(ii) last step: (sqrt3/2) s = 1/4 + 3c/4 iff (sqrt3 s - 1)^2 = 0
ss = np.linspace(0, 1 / 3, 10001); f = np.sqrt(3) / 2 * ss - .25 - .75 * ss ** 2
print("P3 PRIV(ii): max over s in [0,1/3] of (sqrt3/2)s - 1/4 - (3/4)s^2 = %.3e at s = %.4f (zero only at 1/sqrt3 = %.4f)"
      % (f.max(), ss[f.argmax()], 1 / np.sqrt(3)))
