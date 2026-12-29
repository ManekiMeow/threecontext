"""Referee checks for round4/rank1 (independent code).
Part A: every context (any size n) of the 22 rlz.py realizations: R3-F6 (i)-(ii), generalized triple identity
        tr(P_L Pi_Y Pi_Z) = (n - 9 - r)/8, tr Omega = r + 8 Re tr(P_L Pi_Y Pi_Z), trine planes T_k reduce all Pi, E = 0.
Part B: rank-one 10-contexts: RK1-TRIPLE, RK1-ID (a)-(f) for both X, RK1-CHAR spectrum, GP8 D_X data.
Part C: RK1-SPLIT: splits of Y/Z events and Y-Z edge blow-ups leave E|S_A, U, U0 unchanged.
Run: OMP_NUM_THREADS=1 python3 verify_rank1.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases, split, blow, edges_between

TOL = 1e-8

def onb(M, tol=TOL):
    if M.shape[1] == 0: return M
    u, s, _ = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]

def kernel_within(Q, M, tol=TOL):
    """ONB of {Q x : M Q x = 0}, Q with orthonormal columns."""
    if Q.shape[1] == 0: return Q
    _, s, vh = np.linalg.svd(M @ Q); r = int((s > tol).sum())
    return Q @ vh[r:].conj().T

def ctx_data(R, k):
    A = R.I[k]; X, W = [j for j in range(3) if j != k]
    VA = R.V[:, A]; psi = R.psi
    Ap = onb(VA - np.outer(psi, psi.conj() @ VA))
    E = R.E
    U = kernel_within(Ap, E)
    L = onb(Ap - U @ (U.conj().T @ Ap))
    return A, X, W, VA, Ap, U, L

def partA(R, k):
    A, X, W, VA, Ap, U, L = ctx_data(R, k)
    n = len(A); PY, PZ, PA, E = R.Pi[X], R.Pi[W], R.Pi[k], R.E
    r = np.linalg.matrix_rank(E @ VA, tol=TOL)
    out = dict(n=n, r=r, dimAp=Ap.shape[1], dimU=U.shape[1], dimL=L.shape[1])
    e = 0.0
    if U.shape[1]:
        e = max(e, np.abs((PY + PZ) @ U - U / 2).max())
        Pu = (PY - PZ) @ U
        e = max(e, np.abs(Pu.conj().T @ Pu - 0.75 * np.eye(U.shape[1])).max())      # <p_u|p_u'> = 3/4 <u|u'>
        e = max(e, np.abs(U.conj().T @ Pu).max(), np.abs(R.psi.conj() @ Pu).max())  # p_u perp U, psi
        e = max(e, np.abs(U.conj().T @ PY @ U - 0.25 * np.eye(U.shape[1])).max())   # <u'|Pi_Y|u> = <u'|u>/4
        e = max(e, np.abs(U.conj().T @ PZ @ U - 0.25 * np.eye(U.shape[1])).max())
        e = max(e, np.abs(PY @ Pu - (0.75 * Pu + 0.375 * U)).max())                 # Pi_Y p_u = 3/4 p_u + 3/8 u
        e = max(e, np.abs(PZ @ Pu - (0.75 * Pu - 0.375 * U)).max())
    out['e_F6i'] = e
    trL = np.trace(L.conj().T @ PY @ PZ @ L) if L.shape[1] else 0
    out['e_trip_gen'] = abs(trL - (n - 9 - r) / 8)
    trOm = np.trace(4 * E @ PA @ E).real
    out['e_trOm'] = abs(trOm - (r + 8 * np.real(trL)))
    out['e_trOm_sum_u'] = abs(trOm - (1 - 9 * R.c[A]).sum())
    U0 = kernel_within(U, PA @ (PY - PZ)) if U.shape[1] else U
    out['n_t'] = U0.shape[1]
    out['bounds_ok'] = (n - 1 - 2 * r) <= U0.shape[1] <= (n - 1 - r)
    # trine planes from U0: reduce all projectors, E = 0, mutually orthogonal, lines at 60 deg
    e2 = 0.0
    Ts = []
    for i in range(U0.shape[1]):
        u = U0[:, i]; p = (PY - PZ) @ u; ph = p / np.linalg.norm(p)
        T = np.column_stack([u, ph]); PT = T @ T.conj().T; Ts.append(T)
        for Pk in (PA, PY, PZ):
            e2 = max(e2, np.abs(PT @ Pk - Pk @ PT).max())
            ev = np.linalg.eigvalsh(T.conj().T @ Pk @ T); e2 = max(e2, abs(ev[0]), abs(ev[1] - 1))
        e2 = max(e2, np.abs(E @ T).max())
        # 60 degrees: |<line_i|line_j>|^2 = 1/4
        lines = []
        for Pk in (PA, PY, PZ):
            w, v = np.linalg.eigh(T.conj().T @ Pk @ T); lines.append(T @ v[:, -1])
        for a in range(3):
            for b in range(a + 1, 3):
                e2 = max(e2, abs(abs(lines[a].conj() @ lines[b]) ** 2 - 0.25))
    if Ts:
        TT = np.column_stack(Ts); e2 = max(e2, np.abs(TT.conj().T @ TT - np.eye(TT.shape[1])).max())
    out['e_trines'] = e2
    return out

def partB(R, k):
    A, X0, W0, VA, Ap, U, L = ctx_data(R, k)
    PA, E, P, psi = R.Pi[k], R.E, R.P, R.psi
    s = np.sqrt(R.c); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    l = L[:, 0]; h = E @ l; lam = l.conj() @ VA
    out = {}
    out['e_T1'] = np.abs(E @ VA - np.outer(h, lam)).max()
    out['e_h'] = abs(np.linalg.norm(h) ** 2 - 0.25)
    out['e_lam'] = np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[A])).max()
    PY, PZ = R.Pi[X0], R.Pi[W0]
    nuY, nuZ = np.linalg.norm(PY @ l) ** 2, np.linalg.norm(PZ @ l) ** 2
    out['trip'] = abs(l.conj() @ PY @ PZ @ l); out['nuY+nuZ'] = nuY + nuZ
    out['e_lEl'] = abs(l.conj() @ E @ l - (nuY + nuZ - 0.5))
    PU = U @ U.conj().T
    res = []
    for (X, W) in [(X0, W0), (W0, X0)]:
        PX, PW = R.Pi[X], R.Pi[W]; XI = R.I[X]
        kap = PU @ (PX - PW) @ l; nu = np.linalg.norm(PX @ l) ** 2
        d = dict(X=X, sizeX=len(XI), nu=nu, kap=np.linalg.norm(kap))
        d['a_kap'] = np.abs(PU @ PX @ l - kap / 2).max()
        Mf = P + PU / 4 + nu * np.outer(l, l.conj()) + (np.outer(kap, l.conj()) + np.outer(l, kap.conj())) / 2
        d['a_gram'] = np.abs(PA @ PX @ PA - Mf).max()
        v1 = PX @ l; w = 2 * PX @ PW @ l; v2 = 2 * PX @ h
        d['a_v2'] = np.abs(v2 - (v1 + w)).max()
        d['a_PAv2'] = np.abs(PA @ v2 - (nu * l + kap)).max()
        d['a_wv1'] = abs(v1.conj() @ w); d['a_norm'] = abs(np.linalg.norm(v2) ** 2 - nu - np.linalg.norm(w) ** 2)
        phi = v2.conj() @ R.V[:, XI]
        # (b) edge, (c) row, (e1) reality, (f) Gram on pairs without common X-neighbour
        eb = ec = ee1 = ef = 0.0; nf = 0
        for i, a in enumerate(A):
            N = [j for j, x in enumerate(XI) if adj[a, x]]
            for j in N:
                eb = max(eb, abs(G[a, XI[j]] - (3 * s[a] * s[XI[j]] + np.conj(lam[i]) * phi[j])))
            f = R.c[XI[N]].sum(); gk = R.V[:, a].conj() @ kap
            lhs = 3 * R.c[a] * (1 - 3 * f)
            rhs = abs(lam[i]) ** 2 * (nu - (np.abs(phi[N]) ** 2).sum()) + lam[i] * gk
            ec = max(ec, abs(lhs - rhs)); ee1 = max(ee1, abs((lam[i] * gk).imag))
            for i2, a2 in enumerate(A):
                if i2 == i: continue
                if not np.any(adj[a, XI] & adj[a2, XI]):
                    nf += 1
                    gk2 = kap.conj() @ R.V[:, a2]
                    val = 0.75 * s[a] * s[a2] + (nu - 0.25) * np.conj(lam[i]) * lam[i2] + 0.5 * (gk * lam[i2] + np.conj(lam[i]) * gk2)
                    ef = max(ef, abs(val))
        # (d) column, (e2) reality
        ed = ee2 = 0.0
        for j, x in enumerate(XI):
            N = [i for i, a in enumerate(A) if adj[a, x]]
            f = R.c[A[N]].sum(); gx = R.V[:, x]
            lhs = 3 * R.c[x] * (1 - 3 * f)
            rhs = (v2.conj() @ gx) * (gx.conj() @ v1) - abs(phi[j]) ** 2 * (np.abs(lam[N]) ** 2).sum()
            ed = max(ed, abs(lhs - rhs)); ee2 = max(ee2, abs(((w.conj() @ gx) * (gx.conj() @ v1)).imag))
        d.update(b_edge=eb, c_row=ec, e_real1=ee1, f_gram=ef, f_pairs=nf, d_col=ed, e_real2=ee2)
        # RK1-CHAR: spectrum of Pi_A Pi_X Pi_A on A'
        cos2 = np.sort(np.linalg.eigvalsh(Ap.conj().T @ PX @ Ap))
        d['mult_1/2'] = int(np.sum(np.abs(cos2 - 0.25) < 1e-9))
        res.append(d)
    out['X'] = res
    return out

def compare_A(R, R2, k):
    """RK1-SPLIT: E|S_A, U, U0 unchanged (R2 has one more coordinate, old vectors padded by 0)."""
    A = R.I[k]; assert np.array_equal(R2.I[k], A)
    VA = R.V[:, A]; VA2 = R2.V[:, A]
    # same vectors up to phase and padding
    ph = np.array([np.vdot(VA2[:VA.shape[0], i], VA[:, i]) for i in range(len(A))])
    e_vec = np.abs(VA2[:VA.shape[0], :] * ph[None, :] - VA).max() + np.abs(VA2[VA.shape[0]:, :]).max()
    EA = R.E @ VA; EA2 = R2.E @ VA2
    e_E = np.abs(EA2[:VA.shape[0], :] * ph[None, :] - EA).max() + np.abs(EA2[VA.shape[0]:, :]).max()
    _, X, W, _, _, U, _ = ctx_data(R, k); _, X2, W2, _, _, U2, _ = ctx_data(R2, k)
    U0 = kernel_within(U, R.Pi[k] @ (R.Pi[X] - R.Pi[W])) if U.shape[1] else U
    U02 = kernel_within(U2, R2.Pi[k] @ (R2.Pi[X2] - R2.Pi[W2])) if U2.shape[1] else U2
    pad = lambda M: np.vstack([M, np.zeros((R2.D - R.D, M.shape[1]))])
    def same(S1, S2):
        if S1.shape[1] != S2.shape[1]: return 1.0
        if S1.shape[1] == 0: return 0.0
        P1 = pad(S1) @ pad(S1).conj().T; P2 = S2 @ S2.conj().T; return np.abs(P1 - P2).max()
    return e_vec, e_E, U.shape[1], U2.shape[1], U0.shape[1], U02.shape[1], same(U, U2), same(U0, U02)

if __name__ == "__main__":
    Rs = [fix_phases(R) for R in base_realizations() + extra_realizations() + split_realizations()]
    print("=== Part A: all contexts, all realizations ===")
    worst = {}
    for R in Rs:
        for k in range(3):
            o = partA(R, k)
            for key in ('e_F6i', 'e_trip_gen', 'e_trOm', 'e_trOm_sum_u', 'e_trines'):
                worst[key] = max(worst.get(key, 0), o[key])
            print("%-42s ctx%d n=%2d r=%2d dimU=%2d n_t=%2d bounds %s | F6i %.1e trip %.1e trOm %.1e sum_u %.1e trines %.1e" % (
                R.name[:42], k, o['n'], o['r'], o['dimU'], o['n_t'], o['bounds_ok'], o['e_F6i'], o['e_trip_gen'],
                o['e_trOm'], o['e_trOm_sum_u'], o['e_trines']))
    print("worst Part A:", {k: "%.1e" % v for k, v in worst.items()})
    print("=== Part B: rank-one 10-contexts ===")
    wB = {}
    for R in Rs:
        for k in range(3):
            if len(R.I[k]) != 10: continue
            A = R.I[k]
            if np.linalg.matrix_rank(R.E @ R.V[:, A], tol=TOL) != 1: continue
            o = partB(R, k)
            print("%-42s ctx%d T1 %.1e h %.1e lam %.1e trip %.1e nuY+nuZ %.3f lEl %.1e c(A)>0: %s" % (
                R.name[:42], k, o['e_T1'], o['e_h'], o['e_lam'], o['trip'], o['nuY+nuZ'], o['e_lEl'], R.c[A].min() > 1e-12))
            for d in o['X']:
                print("   X=ctx%d |X|=%d nu=%.3f |kap|=%.1e  a: %.1e %.1e %.1e %.1e %.1e %.1e  edge %.1e row %.1e col %.1e real %.1e/%.1e gram(f) %.1e on %d pairs  mult(1/2)=%d" % (
                    d['X'], d['sizeX'], d['nu'], d['kap'], d['a_kap'], d['a_gram'], d['a_v2'], d['a_PAv2'], d['a_wv1'], d['a_norm'],
                    d['b_edge'], d['c_row'], d['d_col'], d['e_real1'], d['e_real2'], d['f_gram'], d['f_pairs'], d['mult_1/2']))
                for key in ('a_kap', 'a_gram', 'a_v2', 'a_PAv2', 'a_wv1', 'a_norm', 'b_edge', 'c_row', 'd_col', 'e_real1', 'e_real2', 'f_gram'):
                    wB[key] = max(wB.get(key, 0), d[key])
    print("worst Part B:", {k: "%.1e" % v for k, v in wB.items()})
    print("=== Part C: RK1-SPLIT ===")
    rng = np.random.default_rng(11)
    wC = 0.0
    for R in Rs:
        for k in range(3):
            if len(R.I[k]) != 10: continue
            X, W = [j for j in range(3) if j != k]
            variants = []
            for Xc in (X, W):
                u = int(R.I[Xc][rng.integers(len(R.I[Xc]))])
                a = 0.5 * np.exp(1j * rng.uniform(0, 6.28))
                variants.append(("split ctx%d ev%d" % (Xc, u), fix_phases(split(R, u, a))))
            Eyz = edges_between(R, X, W)
            if Eyz:
                (u, v) = Eyz[int(rng.integers(len(Eyz)))]
                variants.append(("blow-up %d-%d" % (u, v), blow(R, u, v, 0.4 + 0.3j, 0.5 - 0.2j, ph=(np.exp(0.3j), np.exp(1.2j)))))
            for (nm, R2) in variants:
                e_vec, e_E, dU, dU2, dU0, dU02, sU, sU0 = compare_A(R, R2, k)
                wC = max(wC, e_vec, e_E, sU, sU0)
                print("%-42s ctx%d %-22s vec %.1e E|S_A %.1e dimU %d->%d dimU0 %d->%d  U %.1e U0 %.1e" % (
                    R.name[:42], k, nm, e_vec, e_E, dU, dU2, dU0, dU02, sU, sU0))
    print("worst Part C: %.1e" % wC)
