"""Checks for NOTES.md entries 2-4 (eight common trine planes, (10,11,11)).
Part 1: synthetic subspace models psi + 8 trines + tail R (dim 3, 4, 5 <-> d = 20, 21, 22) with Y_R, Z_R 2-dim and
        <l|Pi_Y Pi_Z|l> = 0; random orthonormal event bases (NOT GHZ realizations): operator/basis identities E1, E2, E4, E5.
Part 2: test realizations of rlz.py with a rank-one 10-context and eight planes (point blow-ups, splits): general forms
        of E4, E5 and of the COL/ROW identities E6 (these use the edge formula, i.e. real GHZ structure).
Run: OMP_NUM_THREADS=1 python3 check_tail.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(11)
proj = lambda vs: sum(np.outer(v, v.conj()) for v in vs)
def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]
def rand_basis(Q, psi):
    """random ONB of span(Q) (Q orthonormal columns, psi in span) with <g|psi> > 0"""
    n = Q.shape[1]
    W, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    G = Q @ W
    ov = G.conj().T @ psi
    return G * (ov / np.abs(ov))[None, :]

def synth(td):
    # tail R = C^td inside C^(17+td); l, Y_R = span(y1,y2), Z_R = span(z1,z2) with <l|P_Y P_Z|l> = 0
    for _ in range(1000):
        M = rng.normal(size=(td, 5)) + 1j * rng.normal(size=(td, 5))
        l = M[:, 0] / np.linalg.norm(M[:, 0])
        YR = orth(M[:, 1:3]); ZR = orth(M[:, 3:5])
        if td == 3:   # force a common line q in Y_R and Z_R (d = 20)
            q = orth(M[:, 1:2])[:, 0]
            YR = orth(np.column_stack([q, M[:, 2]])); ZR = orth(np.column_stack([q, M[:, 3]]))
        PY = YR @ YR.conj().T; PZ = ZR @ ZR.conj().T
        # enforce <l|PY PZ|l> = 0 by rotating Z_R inside a 1-parameter family: solve by Newton on a scalar shift
        def f(t):
            Z2 = orth(ZR + t * np.outer(l, l.conj()) @ ZR) if td > 3 else orth(np.column_stack([ZR[:, 0], ZR[:, 1] + t * M[:, 4]]))
            P2 = Z2 @ Z2.conj().T
            return l.conj() @ PY @ P2 @ l, P2, Z2
        # complex root search on a 2-real-parameter t
        from scipy.optimize import least_squares
        def res(x):
            v, _, _ = f(x[0] + 1j * x[1]); return [v.real, v.imag]
        sol = least_squares(res, [0.1, 0.1], xtol=1e-15, ftol=1e-15, gtol=1e-15)
        v, PZ, ZR = f(sol.x[0] + 1j * sol.x[1])
        if abs(v) < 1e-13 and np.linalg.norm(PY @ l) > 1e-3 and np.linalg.norm(PZ @ l) > 1e-3: break
    d = 17 + td
    Qf, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
    emb = Qf[:, 17:17 + td]                       # tail embedding
    psi = Qf[:, 0]
    tri = lambda k, ang: np.cos(ang) * Qf[:, 1 + 2 * k] + np.sin(ang) * Qf[:, 2 + 2 * k]
    lv = emb @ l; Yv = emb @ YR; Zv = emb @ ZR
    QA = np.column_stack([psi] + [tri(k, 0) for k in range(8)] + [lv])
    QY = np.column_stack([psi] + [tri(k, 2 * np.pi / 3) for k in range(8)] + [Yv[:, 0], Yv[:, 1]])
    QZ = np.column_stack([psi] + [tri(k, 4 * np.pi / 3) for k in range(8)] + [Zv[:, 0], Zv[:, 1]])
    return d, psi, lv, QA, QY, QZ, emb @ PY @ emb.conj().T, emb @ PZ @ emb.conj().T

def part1():
    worst = {}
    for td in (3, 4, 5):
        for rep in range(4):
            d, psi, l, QA, QY, QZ, PYR, PZR = synth(td)
            PA, PY, PZ = QA @ QA.conj().T, QY @ QY.conj().T, QZ @ QZ.conj().T
            P = np.outer(psi, psi.conj()); I = np.eye(d)
            E = PA + PY + PZ - 1.5 * I - 1.5 * P
            nuY = np.linalg.norm(PY @ l) ** 2; nuZ = np.linalg.norm(PZ @ l) ** 2
            yh1 = PY @ l / np.sqrt(nuY); zh1 = PZ @ l / np.sqrt(nuZ)
            t = PY @ zh1; tauY = np.linalg.norm(t); yh2 = t / tauY
            t2 = PZ @ yh1; tauZ = np.linalg.norm(t2); zh2 = t2 / tauZ
            kap = 2 * np.sqrt(nuZ) * tauY
            chk = {}
            chk['triple <l|PY PZ|l>'] = abs(l.conj() @ PY @ PZ @ l)
            chk['yh1 perp zh1'] = abs(yh1.conj() @ zh1)
            chk['Y_R = span(yh1,yh2)'] = np.abs(PYR - proj([yh1, yh2])).max()
            h = E @ l
            chk['E1 h'] = np.linalg.norm(h - (-l / 2 + np.sqrt(nuY) * yh1 + np.sqrt(nuZ) * zh1))
            chk['|h|^2=1/4'] = abs(np.linalg.norm(h) ** 2 - 0.25)
            chk['E1 v2'] = np.linalg.norm(2 * PY @ h - (np.sqrt(nuY) * yh1 + kap * yh2))
            GY = rand_basis(QY, psi); GA = rand_basis(QA, psi)
            a = yh1.conj() @ GY; b = yh2.conj() @ GY; phi = 2 * (h.conj() @ GY)
            chk['E1 phi'] = np.abs(phi - (np.sqrt(nuY) * a + kap * b)).max()
            chk['E1 <l|g_y>'] = np.abs(l.conj() @ GY - np.sqrt(nuY) * a).max()
            chk['E1 sum|phi|^2'] = abs(np.sum(np.abs(phi) ** 2) - (nuY + kap ** 2))
            chk['nuY+kap^2<=1 viol'] = max(0, nuY + kap ** 2 - 1)
            EG = E @ GY
            chk['E2 4|Eg|^2'] = np.abs(4 * np.sum(np.abs(EG) ** 2, 0) - (np.abs(a) ** 2 + np.abs(b) ** 2
                                      + 4 * np.sqrt(nuY) * kap * (np.conj(a) * b).real)).max()
            M4 = P + (PY - P - PYR) / 4 + nuY * np.outer(yh1, yh1.conj())
            chk['E4 PY PA PY'] = np.abs(PY @ PA @ PY - M4).max()
            G = GA.conj().T @ GY
            chk['E5 PA yh2'] = np.linalg.norm(PA @ yh2)
            chk['E5 G conj(b)'] = np.abs(G @ np.conj(b)).max()
            sv = np.sort(np.linalg.svd(G, compute_uv=False))
            chk['E5 sv'] = np.abs(sv - np.sort([1, np.sqrt(nuY)] + [0.5] * 8)).max()
            for k, v in chk.items(): worst[k] = max(worst.get(k, 0), v)
    print("Part 1 (synthetic, d = 20, 21, 22; 12 models): worst errors")
    for k, v in worst.items(): print("   %-24s %.2e" % (k, v))

def part2():
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
    from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
    worst = {}; ncase = 0
    for R in base_realizations() + extra_realizations() + split_realizations():
        R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
        for k in range(3):
            A = R.I[k]
            if len(A) != 10 or R.c[A].min() < 1e-12: continue
            E, P, psi = R.E, R.P, R.psi
            Om = 4 * E @ R.Pi[k] @ E; ev, evec = np.linalg.eigh((Om + Om.conj().T) / 2)
            if (ev > 1e-9).sum() != 1: continue
            VA = R.V[:, A]
            # l: unit vector of A' with E g = <l|g> h ; l = top right singular direction of E restricted to S_A
            u, s, vh = np.linalg.svd(E @ VA); lc = vh[0].conj(); l = VA @ lc; l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
            h = E @ l
            for X in [j for j in range(3) if j != k]:
                Y = R.I[X]
                if R.c[Y].min() < 1e-12: continue
                ncase += 1
                PA, PX = R.Pi[k], R.Pi[X]
                # trine part of S_X: X-lines of the common trine planes = Pi_X applied to (A' - Cl)... use P_{X_R} = Pi_X - P - P_{Xtrine}
                Ap = orth(VA - np.outer(psi, psi.conj() @ VA)); U = orth(Ap - np.outer(l, l.conj() @ Ap))
                W = [j for j in range(3) if j not in (k, X)][0]; PW = R.Pi[W]
                pU = (PX - PW) @ U                      # p_u, the second vectors of the trine planes
                T = orth(np.column_stack([U, pU])); PT = T @ T.conj().T
                PXR = PX @ (np.eye(R.D) - P - PT)       # projector onto X_R
                VY = R.V[:, Y]; c = R.c; s = np.sqrt(c)
                lhs = VY.conj().T @ PA @ VY
                rhs = np.eye(len(Y)) / 4 + 0.75 * np.outer(s[Y], s[Y]) - VY.conj().T @ PXR @ VY / 4 \
                      + np.outer(VY.conj().T @ l, l.conj() @ VY)
                worst['E4-gen'] = max(worst.get('E4-gen', 0), np.abs(lhs - rhs).max())
                # sector vectors: S_X cap S_A^perp ; kernel of G_AX
                Sec = orth(PXR - PXR @ np.outer(l, l.conj()) @ PXR, 1e-9)
                Sec = orth(Sec - PA @ Sec) if Sec.shape[1] else Sec
                secs = [Sec[:, j] for j in range(Sec.shape[1]) if np.linalg.norm(PA @ Sec[:, j]) < 1e-9]
                GAX = G[np.ix_(A, Y)]
                for q in secs:
                    worst['E5-gen kernel'] = max(worst.get('E5-gen kernel', 0), np.abs(GAX @ np.conj(q.conj() @ VY)).max())
                # COL / ROW (general rank-one forms)
                v1 = PX @ l; v2 = 2 * PX @ h; nu = np.linalg.norm(v1) ** 2
                lam = l.conj() @ VA; u_ = 1 - 9 * c
                phi = v2.conj() @ VY
                for j, y in enumerate(Y):
                    N = [a for a in A if adj[a, y]]; n = len(N); Uy = u_[N].sum()
                    col = c[y] * (n - 3 - Uy) - (abs(phi[j]) ** 2 * Uy - ((v2.conj() @ R.V[:, y]) * (R.V[:, y].conj() @ v1)).real)
                    worst['COL-gen'] = max(worst.get('COL-gen', 0), abs(col))
                for i, a in enumerate(A):
                    N = [j for j, y in enumerate(Y) if adj[a, y]]; m = len(N); UYa = u_[[Y[j] for j in N]].sum()
                    row = c[a] * (m - 3 - UYa) - u_[a] * (np.sum(np.abs(phi[N]) ** 2) - nu)
                    worst['ROW-gen'] = max(worst.get('ROW-gen', 0), abs(row))
    print("Part 2 (test realizations, %d (rank-one 10-context, other context) cases): worst errors" % ncase)
    for k, v in worst.items(): print("   %-24s %.2e" % (k, v))

if __name__ == "__main__":
    part1(); part2()
