"""Referee checks at event level.
1. S2-DEG-C(b), general form: |Y| = 10, c_x > 0, |N_Y(x)| >= 4  =>  D_x <= 0, strict unless n = 4 and U = 1 (test realizations with a 10-event context).
2. Fake events for S2-ZDISC / S2-DEG-C(a): an orthonormal basis of S_B (inside an own seven-plane model) whose class values give Z = K_{3,5} (15 edges);
   necessary: nu > 0.8111 (VERDICTS.md); found for sampled nu >= .812.  Consistent with nu_*(10) = .7770.  <g_b|Pi_C|g_b''> = 0 is checked on exactly these 15 pairs.
3. S2-DEG34: exhaustive search for decompositions of K_10 into five K_4 and five K_3; the counting chain on random degree-(3,4) graphs."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, warnings, itertools
warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rlz
n4 = nstrict = 0; mx = -9; mxs = -9
for R in rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations():
    G = R.V.conj().T @ R.V
    for X in range(3):
        for Y in range(3):
            if X == Y or len(R.I[Y]) != 10: continue
            for x in R.I[X]:
                N = [y for y in R.I[Y] if abs(G[x, y]) > 1e-9]
                if R.c[x] < 1e-12 or len(N) < 4: continue
                v = R.Pi[Y] @ R.E @ R.V[:, x]; D = 2 * np.vdot(R.V[:, x], v).real - 4 * np.vdot(v, v).real; U = sum(1 - 9 * R.c[y] for y in N)
                n4 += 1; mx = max(mx, D)
                if not (len(N) == 4 and abs(U - 1) < 1e-9): nstrict += 1; mxs = max(mxs, D)
print("1. events with |Y|=10, n>=4: %d, max D %.2e; not (n=4,U=1): %d, max D there %s" % (n4, mx, nstrict, mxs if nstrict else None))

# 2. fake events
import importlib.util
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref_shape.py')).read().split("err = {}")[0]
ns = {}; exec(src, ns)
def instance(K, uP):  # 9c masses: P 3 events total 3-uP, Q 5 events, 2 isolated; remaining deficit spread; solve rho by bisection on the second moment
    eps = 1 - uP; u = np.r_[np.full(3, uP / 3), np.full(7, eps / 7)]; c = (1 - u) / 9; M, N = c[:3].sum(), c[3:8].sum(); W = c[8:].sum()
    F = lambda r: M * r * r + N * K * K / r / r + (M * r - N * K / r) ** 2 / W - 1
    rs = np.linspace(.2, 6, 20001); v = F(rs); i = np.where(v[:-1] * v[1:] <= 0)[0]
    if len(i) == 0: return None
    a, b = rs[i[0]], rs[i[0] + 1]
    for _ in range(200):
        m = (a + b) / 2
        if F(a) * F(m) <= 0: b = m
        else: a = m
    r = np.r_[np.full(3, a), np.full(5, -K / a), np.zeros(2)]; r[8:] = -(M * a - N * K / a) / W
    return c, r
rng = np.random.default_rng(4); found = []; best = 9
for nu in np.linspace(.76, .95, 191):
    s = instance(3 / (4 * nu - 1), .9999)
    if s is not None: found.append(nu)
print("2. fake K_{3,5} bases exist for nu in [%.3f, %.3f] (sampled); claimed necessary nu > %.4f, with sum c r = 0 used: %.4f" % (min(found), max(found), (3 + 2 * np.sqrt(10)) / 12, .25 + 1.5 / (1 + np.sqrt(14 / 5))))
res = []
for t in range(30000):
    M = ns['build'](10, 2 + t % 3); nu = np.vdot(M['bp'], M['PCp'] @ M['bp']).real
    if not .815 < nu < .97: continue
    s = instance(3 / (4 * nu - 1), .999)
    if s is None: continue
    c, r = s; sv = np.sqrt(c); yv = sv * r; assert abs(sv @ yv) < 1e-10 and abs(yv @ yv - 1) < 1e-10
    A = np.column_stack([sv, yv]); Q, _ = np.linalg.qr(np.column_stack([A, rng.normal(size=(10, 8))])); Q[:, 0] *= np.sign(Q[0, 0]) * np.sign(sv[0]); Q[:, 1] *= np.sign(Q[:, 1] @ yv)
    B = np.column_stack([M['psi'], M['bp'], M['SB'][:, 1:9]]); g = B @ Q.T          # columns g_b: <psi|g_b> = s_b, <b'|g_b> = y_b
    PC = M['SC'] @ M['SC'].conj().T; H = abs(g.conj().T @ PC @ g); E = {(i, j) for i in range(10) for j in range(i + 1, 10) if H[i, j] < 1e-12}
    ok = np.allclose(g.conj().T @ g, np.eye(10)) and np.allclose(abs(M['psi'].conj() @ g), sv)
    res.append((nu, len(E), E == {(i, j) for i in range(3) for j in range(3, 8)}, ok))
    if len(res) >= 10: break
print("   model instances (nu, #pairs with <b|Pi_C|b''> = 0, equal to K_{3,5}, ONB ok):", [(round(a, 3), b, c, d) for a, b, c, d in res])

# 3. K_10 = 5 K_4 + 5 K_3 ?
pid = {}; 
for k, p in enumerate(itertools.combinations(range(10), 2)): pid[p] = k
mask = lambda S: sum(1 << pid[p] for p in itertools.combinations(S, 2))
bl = {k: [(S, mask(S)) for S in itertools.combinations(range(10), k)] for k in (3, 4)}
by = {k: [[m for S, m in bl[k] if m >> i & 1] for i in range(45)] for k in (3, 4)}; full = (1 << 45) - 1; cnt = [0, 0]
def rec(cov, a, b):
    cnt[0] += 1
    if cov == full: cnt[1] += 1; return
    i = ((~cov) & (cov + 1)).bit_length() - 1
    if a:
        for m in by[4][i]:
            if not m & cov: rec(cov | m, a - 1, b)
    if b:
        for m in by[3][i]:
            if not m & cov: rec(cov | m, a, b - 1)
# symmetry: the pair (0,1) lies in {0,1,2,3} (a K_4) or in {0,1,2} (a K_3)
rec(mask((0, 1, 2, 3)), 4, 5); rec(mask((0, 1, 2)), 5, 4)
print("3. exact-cover search: nodes %d, decompositions of K_10 into 5 K_4 + 5 K_3: %d" % tuple(cnt))
bad = 0; tot = 0
for t in range(20000):
    k = rng.integers(0, 11); deg = np.r_[np.full(k, 4), np.full(10 - k, 3)]; Nb = [rng.choice(10, d, replace=False) for d in deg]
    A = np.zeros((10, 10)); 
    for y, S in enumerate(Nb): A[S, y] = 1
    if A.sum(1).max() > 4: continue
    ux, uy = rng.dirichlet(np.full(10, rng.choice([.05, .3, 2.]))), rng.dirichlet(np.full(10, rng.choice([.05, .3, 2.])))
    M81 = (1 - ux) @ A @ (1 - uy); tot += 1; bad += M81 < 22 + k - 1e-9
    e = 45 - (np.triu(A @ A.T, 1) > 0).sum(); bad += k < 5 - e / 3 - 1e-9; bad += (e == 0 and k < 6)
print("   counting chain on %d random graphs (all X-degrees <= 4): violations %d" % (tot, bad))
