"""Referee check of S2-SHAPE and of the inputs of S2-ZDISC, on own synthetic seven-plane models (not synth_bc.py).
Model: psi + 7 trines + N + R', R' of dimension n; C' a RANDOM complex (x-9)-dim subspace of R', b' random complex up to the one
condition that <l_perp|b'><b'|P_C'|l_perp> is real negative; l_perp = L e with L fixed by Prop 3.78(b).  Everything is then
rotated by a random unitary.  Event level: random orthonormal bases of S_A, S_B, S_C (fake events; not a realization), so every
identity that holds for all vectors of the subspaces is tested, with P_XY computed from the definition."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(77)
cr = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
unit = lambda v: v / np.linalg.norm(v)
def build(x, n, smax=5.):
    m = x - 9; e = np.zeros(n, complex); e[0] = 1
    Q, _ = np.linalg.qr(cr(n, m)); PCp = Q @ Q.conj().T               # C'
    w = PCp @ e; t = np.linalg.norm(w) ** 2; f = unit(w - t * e)
    lo = np.sqrt(t / (1 - t)); X = np.exp(1j * rng.uniform(0, 6)); r = lo * np.exp(rng.uniform(0.05, smax)); Y = -X * r
    z = cr(n); z -= np.vdot(e, z) * e; z -= np.vdot(f, z) * f; z = z * rng.uniform(0, 1.2) / max(np.linalg.norm(z), 1e-9) if n > 2 else 0 * z
    bp = unit(X * e + Y * f + z)
    T = np.vdot(e, bp) * np.vdot(bp, PCp @ e); assert abs(T.imag) < 1e-12 and T.real < 0
    L2 = .375 / (.375 - T.real); L = np.sqrt(L2); al = np.sqrt(1 - L2)
    D = 15 + 2 + n; ex = lambda v: np.r_[np.zeros(17, complex), v]
    I = np.eye(D, dtype=complex); psi = I[0]; m_ = I[15]; ph = I[16]
    tri = lambda k, a: np.cos(a) * I[1 + 2 * k] + np.sin(a) * I[2 + 2 * k]
    lp = ex(L * e); l = al * ph + lp; y = m_ / 2 + np.sqrt(3) / 2 * ph; zz = m_ / 2 - np.sqrt(3) / 2 * ph
    bp = ex(bp); bp = bp * np.exp(1j * np.angle(np.vdot(bp, lp)))       # beta > 0
    SA = np.array([psi] + [tri(k, 0) for k in range(7)] + [m_, l]).T
    SB = np.array([psi] + [tri(k, 2 * np.pi / 3) for k in range(7)] + [y, bp]).T
    SC = np.array([psi] + [tri(k, 4 * np.pi / 3) for k in range(7)] + [zz] + [ex(Q[:, j]) for j in range(m)]).T
    W, _ = np.linalg.qr(cr(D, D))
    Pc = np.zeros((D, D), complex); Pc[17:, 17:] = PCp
    return dict(D=D, psi=W @ psi, m=W @ m_, ph=W @ ph, l=W @ l, lp=W @ lp, bp=W @ bp, y=W @ y, z=W @ zz, SA=W @ SA, SB=W @ SB, SC=W @ SC,
                PCp=W @ Pc @ W.conj().T, a=al ** 2)
def basis(S):  # random orthonormal basis of span(S) with <psi|g> > 0
    k = S.shape[1]; U, _ = np.linalg.qr(cr(k, k)); return S @ U
err = {}
def up(k, v): err[k] = max(err.get(k, 0), float(np.max(np.abs(v))))
cnt = 0; ndet = []; gapneg = 0; eq19 = 0; mins = []
for x in (10, 11, 12):
    for n in range(x - 8, x - 8 + 3):
        for rep in range(20):
            M = build(x, n); cnt += 1; D = M['D']; psi, l, lp, bp, m, y, z, PCp, a = [M[k] for k in ('psi', 'l', 'lp', 'bp', 'm', 'y', 'z', 'PCp', 'a')]
            GA, GB, GC = basis(M['SA']), basis(M['SB']), basis(M['SC'])
            PA, PB, PC = [g @ g.conj().T for g in (GA, GB, GC)]; P = np.outer(psi, psi.conj()); E = PA + PB + PC - 1.5 * np.eye(D) - 1.5 * P
            up('Epsi', E @ psi); up('trABC', np.trace(PA @ PB @ PC)); up('orth', [np.linalg.norm(PA @ m - m), np.linalg.norm(l) - 1])
            be = np.vdot(bp, lp).real; tau = 3 * a / (8 * be); ga = be + 2 * tau
            nu = np.vdot(bp, PCp @ bp).real; nB = np.vdot(l, PB @ l).real; nC = np.vdot(l, PC @ l).real
            up('nuB', nB - (.75 * a + be ** 2)); up('nuC', nC - (.75 * a + np.linalg.norm(PCp @ lp) ** 2)); up('S2', np.vdot(bp, PCp @ lp) + tau)
            h = al = None; h = np.sqrt(a) * M['ph'] + be * bp + PCp @ lp - lp / 2
            up('Em', E @ m); up('El', E @ l - h); up('E on A', E @ GA - np.outer(h, l.conj() @ GA))
            up('E on C', E @ GC - np.outer(l, l.conj() @ GC) - (np.outer(bp, bp.conj()) - .5 * np.eye(D)) @ PCp @ GC)
            lam = l.conj() @ GC; th = lp.conj() @ PCp @ GC; eta = bp.conj() @ GC
            Dx = lambda G, Pi: np.array([2 * np.vdot(g, Pi @ E @ g).real - 4 * np.linalg.norm(Pi @ E @ g) ** 2 for g in G.T])
            up('col defect', Dx(GC, PB) - ((1 - 4 * nB) * abs(lam) ** 2 - (lam.conj() * (th + 2 * be * eta)).real))
            PAB, PAC, PBC = -Dx(GA, PB).sum(), -Dx(GA, PC).sum(), -Dx(GB, PC).sum()
            up('sym', [PAB + Dx(GB, PA).sum(), PAC + Dx(GC, PA).sum(), PBC + Dx(GC, PB).sum()])
            up('PAB', [PAB - .75 * a - 4 * tau ** 2, PAB - ga ** 2 + nB]); up('PAC', PAC - .75 * a - 4 * be ** 2 * nu); up('PBC', PBC - 4 * nB * nC + 1.5 * a)
            wB = 2 * PB @ PC @ l; wC = 2 * PC @ PB @ l; up('w', [PAB - np.linalg.norm(wB) ** 2, PAC - np.linalg.norm(wC) ** 2])
            # inputs of ZDISC on fake events: (T2) entry and the frame sums, b-events
            s = (psi.conj() @ GB); yb = bp.conj() @ GB          # s complex here: compare phase-free forms
            K = GB.conj().T @ PC @ GB; up('T2 entries', K - np.eye(10) / 4 - .75 * np.outer(s.conj(), s) - (nu - .25) * np.outer(yb.conj(), yb))
            up('frame', [np.vdot(s, yb), np.linalg.norm(yb) - 1])
            if x == 10:
                cp = M['SC'][:, 9]; bC = abs(np.vdot(cp, lp)); up('gram1', be * bC * np.sqrt(nu) - .375 * a)
                V = np.column_stack([lp, bp, cp]); g3 = np.linalg.det(V.conj().T @ V).real; up('gram2', g3 - ((1 - nu) * (1 - a) - be ** 2 - bC ** 2 - .75 * a))
                assert g3 > -1e-12; r3 = np.linalg.matrix_rank(V, 1e-9); rk = np.linalg.matrix_rank(np.column_stack([GA, GB, GC]), 1e-9); up('d=17+r', rk - 17 - r3)
                eq19 += (abs(g3) < 1e-12) == (rk == 19); ndet.append(g3); gapneg += (nB + nC + nu > 1 - a / 4 + a * nu + 1e-12); mins.append(min(nB, nC, nu))
print(cnt, "models; errors:", {k: float("%.1e" % v) for k, v in err.items()})
print("x=10: det range %.2e..%.2e, det=0 <=> rank 19 in %d/%d models; violations of nuB+nuC+nu <= 1-a/4+a nu: %d; max of min(nuB,nuC,nu) %.4f (bound 11/32 = %.5f)" % (min(ndet), max(ndet), eq19, len(ndet), gapneg, max(mins), 11 / 32))
