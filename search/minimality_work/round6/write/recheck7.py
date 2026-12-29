"""Task 0, numerical part: formulas of Lemmas 3.73-3.74, Propositions 3.75, 3.78 and 3.79 of exclusions/13, typed in from
the text.  Configurations: the synthetic seven-plane model of round5/verify-seven/ref_synth.py (Y = B, Z = C), the
synthetic aligned model of round5/verify-aligned2/vcheck.py and the 21 test realizations of round3/verify-d20/rlz.py.
Run: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 recheck7.py"""
import os, sys, io, contextlib, importlib.util, itertools, warnings
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
warnings.filterwarnings("ignore"); sys.dont_write_bytecode = True
import numpy as np
W5 = '/home/user/threecontext/search/minimality_work/round5/'
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    return m
S7 = load('s7', W5 + 'verify-seven/ref_synth.py')
AL = {}; exec(open(W5 + 'verify-aligned2/vcheck.py').read().split('\nerr = 0.0')[0], AL)
rng = np.random.default_rng(77)
ip, nz = np.vdot, np.linalg.norm
op = lambda a, b: np.outer(a, np.conj(b))
cr = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
W = {}
def rec(k, v): W[k] = max(W.get(k, 0.0), float(np.max(np.abs(v))))
def show(t):
    print(t)
    for k, v in W.items(): print('   %-66s %.2e' % (k, v))
    W.clear()
def eigsp(M, val, tol=1e-9):
    w, V = np.linalg.eigh((M + M.conj().T) / 2); return V[:, np.abs(w - val) < tol]
r3 = np.sqrt(3); n = 0
for (x, k) in [(10, 2), (10, 3), (11, 3), (11, 4), (12, 4), (12, 5)]:
    for rep in range(6):
        M = S7.build(x, k, rng); n += 1; I = np.eye(M['d']); P = M['P']; PA = M['PA']; PY, PZ = M['PB'], M['PC']
        E = PA + PY + PZ - 1.5 * I - 1.5 * P; l, lp, al = M['l'], M['lperp'], M['alpha']; m, ph = M['m'], M['ph']
        U = np.column_stack([t[0] for t in M['tri']] + [m]); PU = U @ U.conj().T
        rec('3.74(b) U in ker E', E @ U)
        a, b = U @ cr(8), U @ cr(8); pu = lambda u: (PY - PZ) @ u
        rec('3.74(b) (Y+Z)u = u/2, (Y+Z)p_u = (3/2)p_u', np.abs((PY + PZ) @ a - a / 2) + np.abs((PY + PZ) @ pu(a) - 1.5 * pu(a)))
        rec('3.74(b) <p_u2|p_u> = (3/4)<u2|u>, <u2|Y|u> = <u2|u>/4', abs(ip(pu(b), pu(a)) - .75 * ip(b, a)) + abs(ip(b, PY @ a) - ip(b, a) / 4) + abs(ip(b, PZ @ a) - ip(b, a) / 4))
        rec('3.74(b) Y u, Z u', np.abs(PY @ a - a / 4 - pu(a) / 2) + np.abs(PZ @ a - a / 4 + pu(a) / 2))
        rec('3.74(b) Y p_u, Z p_u', np.abs(PY @ pu(a) - 3 / 8 * a - .75 * pu(a)) + np.abs(PZ @ pu(a) + 3 / 8 * a - .75 * pu(a)))
        nu = {0: nz(PY @ l) ** 2, 1: nz(PZ @ l) ** 2}
        rec('3.74(d) <l|YZ|l> = 0, <l|El> = nu_Y + nu_Z - 1/2, sum <= 1', abs(ip(l, PY @ PZ @ l)) + abs(ip(l, E @ l) - nu[0] - nu[1] + .5) + max(0, nu[0] + nu[1] - 1))
        h = E @ l; g = PA @ cr(M['d'])
        rec('3.75 Eg = <l|g>h, |h| = 1/2', np.abs(E @ g - ip(l, g) * h).max() + abs(nz(h) - .5))
        X1 = [op(M['bp'], M['bp']), sum(op(c, c) for c in M['Cp'])]
        t = ip(m, m).real
        for i, (PX, PXc) in enumerate([(PY, PZ), (PZ, PY)]):
            kap = PU @ (PX - PXc) @ l; v1 = PX @ l; w = 2 * PX @ PXc @ l; v2 = 2 * PX @ h
            rec('3.75(a) P_U X l = kappa/2, kappa_Xc = -kappa', np.abs(PU @ v1 - kap / 2) + np.abs(PU @ PXc @ l + kap / 2))
            rec('3.75(a) A X A', PA @ PX @ PA - (P + PU / 4 + nu[i] * op(l, l) + (op(kap, l) + op(l, kap)) / 2))
            rec('3.75(a) v2 = v1 + w, w perp v1, |v2|^2, A v2', np.abs(v2 - v1 - w).max() + abs(ip(w, v1)) + abs(nz(v2) ** 2 - nu[i] - nz(w) ** 2) + np.abs(PA @ v2 - nu[i] * l - kap).max())
            sg = 1 if i == 0 else -1; xN = M['yN'] if i == 0 else M['zN']; P1, Q1 = X1[i], X1[1 - i]
            kX = ip((PX - PXc) @ m, l)
            rec('3.75(g) kappa_X = k_X m; 3.78(c) kappa = +-(r3/2) alpha m', np.abs(kap - kX * m) + np.abs(kap - sg * r3 / 2 * al * m))
            ev = np.sort(np.linalg.eigvalsh(np.array([[nu[i], np.conj(kX) / 2], [kX / 2, .25]])))
            w9 = np.sort(np.linalg.eigvalsh(PA @ (PX - P) @ PA))[-9:]
            rec('3.75(g) principal cosines', np.sort(np.concatenate([np.full(7, .25), ev])) - w9)
            q = nz(P1 @ lp); rec('3.78(d) sum and product of kappa_8, kappa_9', abs(ev.sum() - nu[i] - .25) + abs(np.sqrt(ev.prod()) - q / 2))
            rec('3.78(c) nu_X, v1, w_X', abs(nu[i] - .75 * al ** 2 - q ** 2) + np.abs(v1 - sg * r3 / 2 * al * xN - P1 @ lp).max() + np.abs(w - sg * r3 / 2 * al * xN - 2 * P1 @ Q1 @ lp).max())
        rec('3.78(a) phat, y_N, z_N, l', np.abs(2 / r3 * (PY - PZ) @ m - ph).max() + np.abs(M['yN'] - m / 2 - r3 / 2 * ph).max() + np.abs(M['zN'] - m / 2 + r3 / 2 * ph).max() + abs(ip(M['yN'], M['zN']) + .5) + np.abs(l - al * ph - lp).max())
        rec('3.78(b)', ip(lp, X1[0] @ X1[1] @ lp) + 3 / 8 * al ** 2)
        b1 = M['bp']; t = ip(b1, lp); b1 = b1 * t / abs(t); be = ip(b1, lp).real
        rec('3.78(f)', abs(ip(b1, X1[1] @ lp) + 3 / 8 * al ** 2 / be) + np.abs(E @ M['yN'] - r3 / 2 * al * l).max() + np.abs(E @ b1 - be * l - (X1[1] - I / 2) @ b1).max())
        rec('3.78(f) alpha^2 <= 1/3, nu_B <= beta violated', max(0, al ** 2 - 1 / 3, nu[0] - be))
show('Lemma 3.74(b), (d), Propositions 3.75(a), (g), 3.78(a)-(d), (f): %d synthetic seven-plane configurations' % n)
for trial in range(24):
    dY, dZ = [(0, 0), (0, 2), (2, 0), (1, 1), (2, 1), (1, 2)][trial % 6]
    kap, lam, psi, u, v, m, Ys, Zs, GA, GY, GZ = AL['synth'](dY, dZ); D = len(psi); I = np.eye(D); P = op(psi, psi)
    pr = lambda B: B @ B.conj().T; PA, PY, PZ = pr(GA), pr(GY), pr(GZ); E = PA + PY + PZ - 1.5 * I - 1.5 * P
    q = kap * (1 - kap) / 2; C = u @ np.diag(kap) @ u.conj().T; K = P - C; Q = u @ np.diag(q) @ u.conj().T
    rec('3.79(c) A Z A = P + sum lam^2 uu = (I+K)/2', np.abs(PA @ PZ @ PA - P - u @ np.diag(lam ** 2) @ u.conj().T) + np.abs(PA @ PZ @ PA - (PA + K) / 2))
    rec('3.79(c) A Y A = P + C^2 = K^2', np.abs(PA @ PY @ PA - P - C @ C) + np.abs(PA @ PY @ PA - K @ K))
    rec('3.79(c) Gamma = P - Q = (I+K)/2 + K^2/2 - I/2', np.abs(PA @ PY @ PZ @ PA - P + Q) + np.abs(PA @ PZ @ PY @ PA - P + Q) + np.abs(P - Q - K / 2 - K @ K / 2))
    for G, B in ((GA, u), (GY, v), (GZ, m)):
        c = np.abs(psi.conj() @ G) ** 2; co = B.conj().T @ G
        rec('3.79(b) (L) as 1 - 9c - 4|Eg|^2 = 8(sum q|x_j|^2 - c)', 1 - 9 * c - 4 * np.sum(np.abs(E @ G) ** 2, 0) - 8 * (q @ np.abs(co) ** 2 - c))
    Phi = GA.conj().T @ (2 * PZ - I) @ GY; KA = GA.conj().T @ K @ GA
    rec('3.79(e) Phi Phi* = I, Phi s_Y = s_A, G_AY = K Phi, G G* = (I+K)/2', np.abs(Phi @ Phi.conj().T - np.eye(10)).max() + np.abs(Phi @ (psi.conj() @ GY) - psi.conj() @ GA).max() + np.abs(GA.conj().T @ GY - KA @ Phi).max() + np.abs(GA.conj().T @ PZ @ GA - (np.eye(10) + KA) / 2).max())
show('Proposition 3.79(b), (c), (e): 24 synthetic aligned configurations')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations(); ns = nd = 0
for R in Rs:
    d = R.V.shape[0]; I = np.eye(d); E = R.E; P = R.P
    for X, Y, Z in itertools.permutations(range(3)):
        PX, PY, PZ = R.Pi[X], R.Pi[Y], R.Pi[Z]
        w, V = np.linalg.eigh(PY @ (I - PX) @ PY); QS = V[:, w > 1 - 1e-9]                       # S_Y cap S_X^perp
        if QS.shape[1]:
            ns += 1; q = QS @ cr(QS.shape[1]); q2 = QS @ cr(QS.shape[1]); GZ = R.V[:, R.I[Z]]
            rec('3.73(a) Eq = Zq - q/2, <Eq2|Eq> = <q2|q>/4', np.abs(E @ q - PZ @ q + q / 2).max() + abs(ip(E @ q2, E @ q) - ip(q2, q) / 4))
            rec('3.73(a) <q|Eg_z> = <q|g_z>/2; (b) equality', np.abs(q.conj() @ E @ GZ - q.conj() @ GZ / 2).max() + np.abs(np.sum(np.abs(QS.conj().T @ GZ) ** 2, 0) - 4 * np.sum(np.abs(QS.conj().T @ E @ GZ) ** 2, 0)).max())
            uz = 4 * np.sum(np.abs(E @ GZ) ** 2, 0); rec('3.73(b) |P_Q g_z|^2 <= u_z violated', max(0, (np.sum(np.abs(QS.conj().T @ GZ) ** 2, 0) - uz).max()))
        # (d): spectral form of the block expression for the pair (Y, Z): Y' + Z' has eigenvalues 1 +- k_j (blocks), 1 (sectors), 2 (cap), 0
        T = (PY - P) + (PZ - P); w, V = np.linalg.eigh((T + T.conj().T) / 2)
        for x in R.I[X]:
            if R.c[x] < 1e-12: continue
            g = R.V[:, x]; wx = g - R.psi * ip(R.psi, g); co = np.abs(V.conj().T @ wx) ** 2
            wt = np.where(np.abs(w) < 1e-9, 1.0, np.where(np.abs(w - 2) < 1e-9, 9.0, np.where(np.abs(w - 1) < 1e-9, 1.0, np.where(w > 1, (2 * (w - 1) + 1) ** 2, (2 * (1 - w) - 1) ** 2))))
            rec('3.73(d) u_x = block expression', (1 - 9 * R.c[x]) - wt @ co); nd += 1
show('Lemma 3.73(a), (b), (d) on the test realizations: %d sector cases, %d event-pair cases' % (ns, nd))
