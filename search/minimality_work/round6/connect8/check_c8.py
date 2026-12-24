"""Checks for connect8/NOTES.md (C8-LEVEL, C8-SPARSE, C8-WIDE, C8-KAPPA, C8-BUDGET, C8-TS).
Part 1: the elementary inequalities (scans on fine grids; exact algebra is in NOTES.md).
Part 2: synthetic subspace models of check_tail.py (psi + 8 trines + tail R, d = 20, 21, 22; NOT GHZ realizations):
        tau_Y^2 <= (1 - nuY - nuZ)/(1 - nuY), kappa_Y^2 <= 4 nuZ (1 - nuY - nuZ)/(1 - nuY) (equality for d = 20),
        same for Z; the C8-TS bound |Q_yy' - (3/4)s s'| <= max(1/4, |nu - 1/4|) |t_y||t_y'| for the EP-YGRAM form Q.
Part 3: rlz.py test realizations, rank-one 10-contexts with eight planes: (T2)-entry at every pair a != a',
        C8-TS at every X-pair with disjoint A-neighbourhoods, C8-BUDGET general form 4c(n-3-U)(1-U) <= |<w|g>|^2.
Run: OMP_NUM_THREADS=1 python3 check_c8.py"""
import os, sys, warnings
warnings.filterwarnings("ignore")
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

worst = {}; cnt = {}
def rec(k, v):
    worst[k] = max(worst.get(k, -np.inf), float(v)); cnt[k] = cnt.get(k, 0) + 1

# ---------------- Part 1 ----------------
def part1():
    # curve 81 u u' = K^2 (1-u)(1-u'), param by t = rho^2: u = t/(9+t), u' = (K^2/t)/(9 + K^2/t)
    for K in np.concatenate([np.linspace(1.0001, 8.999, 400), np.linspace(3.0, 50, 200)]):
        t = np.exp(np.linspace(-12, 12, 20001))
        u = t / (9 + t); up = (K * K / t) / (9 + K * K / t)
        m = (u + up).min()
        if K < 9: rec('min(u+u\') - 2K/(9+K) (must be ~0, >= -1e-6)', -(m - 2 * K / (9 + K)))
        if K >= 3: rec('K>=3: 1/2 - min(u+u\') (must be <= 1e-9)', 0.5 - m)
    # star: centre u0, leaves u_l with 9 u0 u_l >= (1-u0)(1-u_l) (K^2 >= 9): k u_l <= 1 - u0 => k <= 1 + 8 u0
    for u0 in np.linspace(1e-4, 1 - 1e-4, 2001):
        ul_min = (1 - u0) / (1 + 8 * u0)
        rec('star: (1-u0)/ul_min - (1+8u0) (must be ~0)', abs((1 - u0) / ul_min - (1 + 8 * u0)))
        # spanning star (k = 9, sum u = 1): u_l = (1-u0)/9 must satisfy 9 u0 u_l >= (1-u0)(1-u_l)
        ul = (1 - u0) / 9
        rec('spanning star violation margin (must be < 0)', 9 * u0 * ul - (1 - u0) * (1 - ul))
    # nu <= 1/2 <=> |K| >= 3 ; nu > 1/2 => K in (1,3)
    nus = np.linspace(1e-4, 1 - 1e-4, 100001); nus = nus[np.abs(4 * nus - 1) > 1e-6]
    K = 3 / (4 * nus - 1)
    rec('nu<=1/2 => |K|>=3 (3 - |K|, must be <= 1e-9)', (3 - np.abs(K[nus <= 0.5])).max())
    rec('nu>1/2 => 1<K<3 (max(1-K, K-3), must be <= 0)', max((1 - K[nus > 0.5]).max(), (K[nus > 0.5] - 3).max()))
    # four disjoint edges need 8K/(9+K) <= 1  <=> K <= 9/7 <=> nu >= 5/6
    rec('K = 9/7 <=> nu = 5/6', abs(3 / (4 * 5 / 6 - 1) - 9 / 7))
    # random check: u-vectors (sum 1, <= 2 zeros); pairs with 9uu' >= (1-u)(1-u') never form two disjoint pairs
    rng = np.random.default_rng(5); bad = 0
    for _ in range(20000):
        u = rng.dirichlet(np.full(10, rng.uniform(0.05, 2)))
        z = rng.integers(0, 3); u[:z] = 0; u /= u.sum()
        ok = [(i, j) for i in range(10) for j in range(i + 1, 10) if 9 * u[i] * u[j] >= (1 - u[i]) * (1 - u[j]) - 1e-15]
        for p in ok:
            for q in ok:
                if len(set(p) | set(q)) == 4: bad += 1
    rec('two disjoint |K|>=3 edges found in random u (must be 0)', bad)

# ---------------- Part 2 ----------------
def part2():
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round5/eightplanes')
    import check_tail as ct
    for td in (3, 4, 5):
        for rep in range(5):
            d, psi, l, QA, QY, QZ, PYR, PZR = ct.synth(td)
            PA, PY, PZ = QA @ QA.conj().T, QY @ QY.conj().T, QZ @ QZ.conj().T
            nuY = np.linalg.norm(PY @ l) ** 2; nuZ = np.linalg.norm(PZ @ l) ** 2
            yh1 = PY @ l / np.sqrt(nuY); zh1 = PZ @ l / np.sqrt(nuZ)
            tY = np.linalg.norm(PY @ zh1); tZ = np.linalg.norm(PZ @ yh1)
            kY2 = 4 * nuZ * tY ** 2; kZ2 = 4 * nuY * tZ ** 2
            bY = 4 * nuZ * (1 - nuY - nuZ) / (1 - nuY); bZ = 4 * nuY * (1 - nuY - nuZ) / (1 - nuZ)
            rec('kappa_Y^2 - bound (must be <= 1e-12)', kY2 - bY)
            rec('kappa_Z^2 - bound (must be <= 1e-12)', kZ2 - bZ)
            rec('tau_Y^2 - (1-nuY-nuZ)/(1-nuY) (<= 1e-12)', tY ** 2 - (1 - nuY - nuZ) / (1 - nuY))
            if td == 3:
                rec('d=20: |kappa_Y^2 - bound| (equality)', abs(kY2 - bY))
                rec('d=20: |kappa_Z^2 - bound| (equality)', abs(kZ2 - bZ))
            rec('nuY + kappa_Y^2 <= 1 (excess)', nuY + kY2 - 1)
            # C8-TS on a random Y-basis: Q_yy' = (3/4)s s' + (nu - 1/4) conj(a)a' - conj(b)b'/4
            GY = ct.rand_basis(QY, psi)
            t = PY @ zh1; yh2 = t / np.linalg.norm(t)
            a = yh1.conj() @ GY; b = yh2.conj() @ GY; s = (GY.conj().T @ psi).real
            tn = np.sqrt(np.abs(a) ** 2 + np.abs(b) ** 2)
            M = max(0.25, abs(nuY - 0.25))
            for i in range(11):
                for j in range(i + 1, 11):
                    Q = 0.75 * s[i] * s[j] + (nuY - 0.25) * np.conj(a[i]) * a[j] - np.conj(b[i]) * b[j] / 4
                    rec('C8-TS: |Q - (3/4)ss\'| - M|t||t\'| (<= 1e-14)', abs(Q - 0.75 * s[i] * s[j]) - M * tn[i] * tn[j])
                    # Q must equal <g_i|Pi_A|g_j> (EP-YGRAM) in the model
                    rec('EP-YGRAM entry in model', abs(GY[:, i].conj() @ PA @ GY[:, j] - Q))

# ---------------- Part 3 ----------------
def part3():
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
    from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
    def orth(M, tol=1e-9):
        if M.shape[1] == 0: return M
        u, sv, vh = np.linalg.svd(M, full_matrices=False); return u[:, sv > tol]
    ncases = 0; names = set()
    for R in base_realizations() + extra_realizations() + split_realizations():
        R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
        c = R.c; s = np.sqrt(np.maximum(c, 0)); uu = 1 - 9 * c; psi = R.psi; E = R.E; D = R.D
        for k in range(3):
            A = list(R.I[k])
            if len(A) != 10 or c[A].min() < 1e-12: continue
            VA = R.V[:, A]
            sv = np.linalg.svd(E @ VA, compute_uv=False)
            if (sv > 1e-8).sum() != 1: continue
            _, _, vh = np.linalg.svd(E @ VA); l = VA @ vh[0].conj(); l = l - psi * (psi.conj() @ l); l /= np.linalg.norm(l)
            h = E @ l; lam = l.conj() @ VA
            others = [j for j in range(3) if j != k]
            Ap = orth(VA - np.outer(psi, psi.conj() @ VA)); Usp = orth(Ap - np.outer(l, l.conj() @ Ap))
            X0, W0 = others
            pU = (R.Pi[X0] - R.Pi[W0]) @ Usp
            nt = Usp.shape[1] - np.linalg.matrix_rank(R.Pi[k] @ pU, tol=1e-8)
            if nt != 8: continue
            T = orth(np.column_stack([Usp, pU])); PT = T @ T.conj().T
            PRr = np.eye(D) - R.P - PT
            names.add(R.name)
            for X in others:
                Y = list(R.I[X])
                if c[Y].min() < 1e-12: continue
                ncases += 1
                PX = R.Pi[X]; v1 = PX @ l; v2 = 2 * PX @ h; w = v2 - v1; nu = np.linalg.norm(v1) ** 2
                phi = v2.conj() @ R.V[:, Y]
                # (T2) entry at every pair (kappa_X = 0 here)
                for i, a in enumerate(A):
                    for i2, a2 in enumerate(A):
                        if a2 == a: continue
                        val = G[a, :] @ (PX @ R.V[:, a2]) if False else R.V[:, a].conj() @ PX @ R.V[:, a2]
                        rec('(T2) entry <g_a|Pi_X|g_a\'> = (3/4)ss\' + (nu-1/4)conj(lam)lam\'',
                            abs(val - (0.75 * s[a] * s[a2] + (nu - 0.25) * np.conj(lam[i]) * lam[i2])))
                # C8-LEVEL/SPARSE: D_X-edges (none expected in the test set)
                for i, a in enumerate(A):
                    for i2, a2 in enumerate(A):
                        if a2 <= a: continue
                        if not any(adj[a, y] and adj[a2, y] for y in Y):
                            rec('D_X edge: |rho rho\' |4nu-1| - 3|', abs(np.sqrt(uu[a] * uu[a2] / (c[a] * c[a2])) * abs(4 * nu - 1) - 3))
                # C8-TS on disjoint X-pairs (general X_R): |t||t'| >= 3 s s'/max(1, |4nu - 1|)
                NA = {y: set(i for i, a in enumerate(A) if adj[a, y]) for y in Y}
                Mx = max(1.0, abs(4 * nu - 1))
                for y in Y:
                    for y2 in Y:
                        if y2 <= y or NA[y] & NA[y2]: continue
                        ty = np.linalg.norm(PX @ PRr @ R.V[:, y]); ty2 = np.linalg.norm(PX @ PRr @ R.V[:, y2])
                        rec('C8-TS: 3ss\'/max(1,|4nu-1|) - |t||t\'| (<= 1e-12)', 3 * s[y] * s[y2] / Mx - ty * ty2)
                # C8-BUDGET general form
                for j, y in enumerate(Y):
                    N = [A[i] for i in NA[y]]; n = len(N); U = uu[N].sum()
                    lhs = 4 * c[y] * (n - 3 - U) * (1 - U); rhs = abs(w.conj() @ R.V[:, y]) ** 2
                    rec('C8-BUDGET: 4c(n-3-U)(1-U) - |<w|g>|^2 (<= 1e-12)', lhs - rhs)
    print("part 3 realizations:", sorted(names), " (A,X) cases:", ncases)

if __name__ == "__main__":
    part1(); part2(); part3()
    for kk, v in worst.items():
        print("  %-75s %.2e  (%d)" % (kk, v, cnt[kk]))
