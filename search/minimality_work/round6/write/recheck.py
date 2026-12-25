"""Re-check of the formulas of exclusions/13-pair-reduction.md, statements 3.84-3.88 and the Section 9 bullet on
Pi_Z E + E Pi_Z, in the notation of that file.  The configurations come from the referees' generators of round 5
(verify-seven/ref_synth.py, verify-eightplanes/ref_synth.py, verify-aligned2/vcheck.py) and the 21 test realizations
of round3/verify-d20/rlz.py; the formulas are typed in here from the text.  Synthetic configurations have no events, so
the statements about edges and neighbourhoods are not tested by them.
Run: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 recheck.py"""
import os, sys, io, contextlib, importlib.util, itertools, warnings
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
warnings.filterwarnings("ignore")
import numpy as np
from fractions import Fraction as F
from math import floor
W5 = '/home/user/threecontext/search/minimality_work/round5/'
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    return m
S7 = load('s7', W5 + 'verify-seven/ref_synth.py'); S8 = load('s8', W5 + 'verify-eightplanes/ref_synth.py')
AL = {}; exec(open(W5 + 'verify-aligned2/vcheck.py').read().split('\nerr = 0.0')[0], AL)
rng = np.random.default_rng(613)
ip = np.vdot                                   # <a|b>
nz = np.linalg.norm
outer = lambda a, b: np.outer(a, np.conj(b))   # a b^dagger
cr = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)
W = {}
def rec(k, v): W[k] = max(W.get(k, 0.0), float(np.max(np.abs(v))))
def onb(B, psi, real=False):
    n = B.shape[1]; Q = np.linalg.qr(rng.normal(size=(n, n)) if real else cr(n, n))[0]; G = B @ Q
    t = G.conj().T @ psi; return G * (t / np.abs(t))[None, :]
def show(title):
    print(title)
    for k, v in W.items(): print('   %-62s %.2e' % (k, v))
    W.clear()

# ---- 3.84 (b)-(f) ----
ncfg = 0
for (x, k) in [(10, 2), (10, 3), (10, 4), (11, 3), (11, 4), (12, 4), (12, 5)]:
    for rep in range(6):
        M = S7.build(x, k, rng); ncfg += 1
        PA, PB, PC, P, psi = M['PA'], M['PB'], M['PC'], M['P'], M['psi']; I = np.eye(M['d'])
        E = PA + PB + PC - 1.5 * I - 1.5 * P
        l, lp, al, b1 = M['l'], M['lperp'], M['alpha'], M['bp']
        t = ip(b1, lp); b1 = b1 * t / abs(t); beta = ip(b1, lp).real
        PC1 = sum(outer(c, c) for c in M['Cp']); w = PC1 @ b1; nBC = nz(w) ** 2
        rec('(b) range of nu_BC violated', 0.0 if 0 < nBC < 1 else 1.0)
        rec('(b) Pi_B Pi_C Pi_B', PB @ PC @ PB - (P + (PB - P - outer(b1, b1)) / 4 + nBC * outer(b1, b1)))
        rec('(b) Pi_C Pi_B Pi_C', PC @ PB @ PC - (P + (PC - P - PC1) / 4 + outer(w, w)))
        SB, SC = np.column_stack(M['SB']), np.column_stack(M['SC'])
        cs = np.sort(np.linalg.svd(SB[:, 1:].conj().T @ SC[:, 1:], compute_uv=False))
        rec('(b) principal cosines', np.sort(np.append(np.full(8, .5), np.sqrt(nBC))) - cs[-9:])
        GB, GC = onb(SB, psi), onb(SC, psi)
        s, om, lam = (psi.conj() @ GB).real, b1.conj() @ GB, l.conj() @ GB
        off = ~np.eye(10, dtype=bool)
        rec('(c) <g_b|Pi_C|g_b2>', (GB.conj().T @ PC @ GB - (.75 * np.outer(s, s) + (nBC - .25) * np.outer(om.conj(), om)))[off])
        eC = (PC1 - I / 2) @ b1
        rec('(d) Eg on S_B', E @ GB - (np.outer(l, lam) + np.outer(eC, om)))
        rec('(d) <e_C|g> on S_C', eC.conj() @ GC - b1.conj() @ GC / 2)
        rec('(d) edge form', 2 * (E @ GB).conj().T @ GC - (2 * np.outer(lam.conj(), l.conj() @ GC) + np.outer(om.conj(), b1.conj() @ GC)))
        nC = nz(PC @ l) ** 2; gam = beta + 3 * al ** 2 / (4 * beta); dlt = beta - 3 * al ** 2 / (4 * beta)
        EG = E @ GB
        D = 2 * np.sum(GB.conj() * (PC @ EG), 0) - 4 * np.sum(np.abs(PC @ EG) ** 2, 0)
        z = om.conj() * lam
        rec('(e) Delta(g)', D - ((1 - 4 * nC) * np.abs(lam) ** 2 - gam * z + 3 * al ** 2 / (2 * beta) * z.real))
        rec('(e) <g_c|Eg_b>', GC.conj().T @ EG - (np.outer(GC.conj().T @ l, lam) + np.outer(GC.conj().T @ b1, om) / 2))
        # a vector of S_B with conj(omega) lambda real (coordinates real in l, b' frame): use y_N, b', psi real combination
        g = rng.normal() * M['psi'] + rng.normal() * M['yN'] + rng.normal() * b1; g = g / nz(g)
        L, O = ip(l, g), ip(b1, g); Dg = 2 * ip(g, PC @ E @ g) - 4 * nz(PC @ E @ g) ** 2
        rec('(e) row form with delta (conj(omega) lambda real)', max(abs((np.conj(O) * L).imag), abs(Dg - ((1 - 4 * nC) * abs(L) ** 2 - dlt * np.conj(O) * L))))
        if (x, k) == (10, 2):
            c1 = M['Cp'][0]; t = ip(c1, b1); c1 = c1 * t / abs(t)
            Q = np.column_stack([l, M['m'], M['yN'], M['zN'], b1, c1]); Gm = Q.conj().T @ Q
            rec('(f) d = 19: Im Gram(l, m, y_N, z_N, b1, c1)', Gm.imag); rec('(f) sign <c1|l_perp> < 0 violated', 0.0 if ip(c1, lp).real < 0 else 1.0)
show('3.84 (b)-(f): %d synthetic seven-plane configurations' % ncfg)

# ---- 3.86 (a)-(c), (f) ----
ncfg = 0
for td in (3, 4, 5):
    for rep in range(8):
        while True:
            nY, nZ = rng.uniform(.02, .95, 2)
            if nY + nZ < .98: break
        d, psi, l, Y1, Y2, Z1, Z2, BA, BY, BZ, PR = S8.model(td, nY, nZ); ncfg += 1
        PA, PY, PZ = (B @ B.conj().T for B in (BA, BY, BZ)); P = outer(psi, psi); I = np.eye(d)
        E = PA + PY + PZ - 1.5 * I - 1.5 * P; h = E @ l; tau = ip(Y2, Z1).real; chi = 2 * np.sqrt(nZ) * tau
        rec('(a) h', h - (-l / 2 + np.sqrt(nY) * Y1 + np.sqrt(nZ) * Z1)); rec('(a) 2 Pi_Y h', 2 * PY @ h - (np.sqrt(nY) * Y1 + chi * Y2))
        rec('(a) nu_Y + chi^2 <= 1 violated', max(0, nY + chi ** 2 - 1))
        G2 = np.array([[1, 2 * np.sqrt(nY) * chi], [2 * np.sqrt(nY) * chi, 1]]); ev, U = np.linalg.eigh(G2)
        rec('(a) G >= 0 violated', max(0, -ev.min())); H = U @ np.diag(np.sqrt(np.abs(ev))) @ U.T
        for real in (False, True):
            GA, GY, GZ = onb(BA, psi), onb(BY, psi, real), onb(BZ, psi)
            s = (psi.conj() @ GY).real; a, b, phi = Y1.conj() @ GY, Y2.conj() @ GY, 2 * (h.conj() @ GY)
            rec('(a) <l|g_y>, phi_y', np.abs(l.conj() @ GY - np.sqrt(nY) * a) + np.abs(phi - np.sqrt(nY) * a - chi * b))
            rec('(a) sum |phi_y|^2', np.sum(np.abs(phi) ** 2) - nY - chi ** 2)
            u = 4 * np.sum(np.abs(E @ GY) ** 2, 0)
            if real:
                A_, B_, Ph = a.real, b.real, phi.real
                rec('(a) u_y, first form', u - (A_ ** 2 + B_ ** 2 + 4 * np.sqrt(nY) * chi * A_ * B_))
                rec('(a) u_y, second form', u - (A_ ** 2 + (1 - 4 * chi ** 2) * B_ ** 2 + 4 * chi * B_ * Ph))
                rec('(d) sum B_y Phi_y = chi', np.sum(B_ * Ph) - chi)
            tr = (I - P - PR) @ GY
            rec('(a) trine part', np.sum(np.abs(tr) ** 2, 0) - (1 - s ** 2 - np.abs(a) ** 2 - np.abs(b) ** 2))
            X = np.vstack([3 * s[None, :], H @ np.vstack([a, b])]); T = np.zeros((3, 3)); T[0, 0] = 9; T[1:, 1:] = G2
            rec('(a) frame: sum = diag(9, G)', X @ X.conj().T - T); rec('(a) frame: norm = 9c + u', np.sum(np.abs(X) ** 2, 0) - 9 * s ** 2 - u)
            PYR = outer(Y1, Y1) + outer(Y2, Y2)
            rec('(b) operator', PY @ PA @ PY - (P + (PY - P - PYR) / 4 + nY * outer(Y1, Y1)))
            off = ~np.eye(11, dtype=bool)
            rec('(b) entries', (GY.conj().T @ PA @ GY - (.75 * np.outer(s, s) + (nY - .25) * np.outer(a.conj(), a) - np.outer(b.conj(), b) / 4))[off])
            O = GA.conj().T @ GY; lam = l.conj() @ GA
            rec('(c) kernel', O @ b.conj()); rec('(c) O conj(a) = sqrt(nu_Y) conj(lam)', O @ a.conj() - np.sqrt(nY) * lam.conj())
            sv = np.sort(np.linalg.svd(O, compute_uv=False) ** 2)
            rec('(c) eigenvalues 1, 1/4 (8), nu_Y', sv - np.sort(np.concatenate([[1, nY], np.full(8, .25)])))
            rec('(f) <g_y|E|g_z>', GY.conj().T @ E @ GZ - (np.outer(GY.conj().T @ l, l.conj() @ GZ) + (PR @ GY).conj().T @ (PR @ GZ) / 2))
show('3.86 (a)-(d), (f): %d synthetic eight-plane tails' % ncfg)
Ug = np.linspace(1e-6, 1 - 1e-6, 2000001); out = []
for n in range(4, 10):
    q = (n - 3 - Ug) ** 2 / np.minimum((n - Ug) * Ug, (9 - n + Ug) * (1 - Ug)); out.append(q.min())
print('3.86 (e): rho_4..rho_9 by a grid:', ' '.join('%.6f' % v for v in out), '| stated 0, 1, 49/15 = %.6f, 25/3 = %.6f, 24, 120' % (49 / 15, 25 / 3))
print('          exact values at the stated U: n=5,6,7:', [F(9 * n - 33) ** 2 / (F(9 * n - 9) * (9 - n)) for n in (5, 6, 7)],
      ' n=8, U=1/5:', (5 - F(1, 5)) ** 2 / ((1 + F(1, 5)) * F(4, 5)), ' n=9, U=6/11:', (6 - F(6, 11)) ** 2 / (F(6, 11) * F(5, 11)))

# ---- 3.87 (a), (c); 3.88 (a), (b), (d) ----
for trial in range(24):
    dY, dZ = [(0, 0), (0, 2), (2, 0), (1, 1), (2, 1), (1, 2)][trial % 6]
    kap, lam, psi, u, v, m, Ys, Zs, GA, GY, GZ = AL['synth'](dY, dZ)
    pr = lambda B: B @ B.conj().T; PA, PY, PZ = pr(GA), pr(GY), pr(GZ)
    sa, sy, sz = ((psi.conj() @ G).real for G in (GA, GY, GZ))
    a, b, c = u.conj().T @ GA, v.conj().T @ GY, m.conj().T @ GZ; ry, rz = pr(Ys) @ GY, pr(Zs) @ GZ
    d_ = lambda w: np.diag(w)
    rec('3.87(a) line 1', GA.conj().T @ GY - (np.outer(sa, sy) + a.conj().T @ d_(kap) @ b)); rec('3.87(a) line 1, second', GA.conj().T @ PZ @ GY - (np.outer(sa, sy) - a.conj().T @ d_(lam ** 2) @ b))
    rec('3.87(a) line 2', GA.conj().T @ GZ - (np.outer(sa, sz) + a.conj().T @ d_(lam) @ c)); rec('3.87(a) line 2, second', GA.conj().T @ PY @ GZ - (np.outer(sa, sz) - a.conj().T @ d_(kap * lam) @ c))
    rec('3.87(a) line 3', GY.conj().T @ GZ - (np.outer(sy, sz) - b.conj().T @ d_(lam) @ c + ry.conj().T @ rz)); rec('3.87(a) line 3, second', GY.conj().T @ PA @ GZ - (np.outer(sy, sz) + b.conj().T @ d_(kap * lam) @ c))
    Ki = outer(psi, psi) - u @ np.diag(1 / kap) @ u.conj().T
    rec('3.87(a) <eta_y|K^-1|eta_z>', GY.conj().T @ GZ - ((PA @ GY).conj().T @ Ki @ PA @ GZ + ry.conj().T @ rz))
sv = np.ones(10) / np.sqrt(10); I10 = np.eye(10); P = np.outer(sv, sv)
for trial in range(24):
    mm = 1 + trial % 8; X = (I10 - P) @ rng.normal(size=(10, mm)); Q = np.linalg.qr(X)[0]; P1 = Q @ Q.T; P2 = I10 - P - P1
    C = P1 / 3 + 2 * P2 / 3; Ct = P1 + P2 / 4; K, Kt = P - C, P - Ct
    rec('3.87(c) I + 4 Kt, 2 I + 3 K, (5P - 3P1) K', np.abs(I10 + 4 * Kt - 5 * P + 3 * P1) + np.abs(2 * I10 + 3 * K - 5 * P - P1) + np.abs((5 * P - 3 * P1) @ K - 5 * P - P1))
    MZ, MY = (I10 + P - C) / 2, P + C @ C
    rec('3.88(a) M_Z, M_Y', np.abs(MZ - 5 * P / 6 - I10 / 6 - P1 / 6) + np.abs(MY - 5 * P / 9 - 4 * I10 / 9 + P1 / 3))
    rec('3.88 M_Z^-1 = P + 3P1 + 6P2, K^-2 = P + 9P1 + (9/4)P2', np.abs(np.linalg.inv(MZ) - P - 3 * P1 - 6 * P2) + np.abs(np.linalg.inv(K @ K) - P - 9 * P1 - 9 * P2 / 4))
show('3.87 (a), (c), 3.88 (a): 24 synthetic aligned configurations and 24 mixed operator models')
print('3.88: U(1..8) =', [min(floor(2 * F(mm) - F(mm * mm, 5)), floor(F(25, 8) * ((9 - mm) - F((9 - mm) ** 2, 10)))) for mm in range(1, 9)])
print('      zeta Gram / (s s2), k = 0..4 :', [F(25, 40) * (F(16, 10) + 6 * (k - F(16, 10))) == F(5, 8) * (6 * k - 8) for k in range(5)])
print('      omega Gram / (s s2): 2-2, 5-5:', [F(25, 10) * (F(4, 10) + F(9, 4) * (k - F(4, 10))) == F(5, 2) * (F(9, 4) * k - F(1, 2)) for k in range(3)],
      [F(4, 10) * (F(25, 10) + 9 * (k - F(25, 10))) == F(2, 5) * (9 * k - 20) for k in range(6)])
t = np.exp(np.linspace(-12, 12, 4001)); w = []
for k in range(5):
    p = (4 - 3 * k) ** 2 / 64; w.append((1 / (1 + t) + 1 / (1 + p / t)).max() - 16 / (8 + abs(4 - 3 * k)))
print('3.88(e): max of 1/(1+T) + 1/(1+T2) minus the bound, k = 0..4:', ' '.join('%.1e' % v for v in w))
for k in (0, 1, 2):
    N1, N2 = list(range(4)), list(range(4 - k, 8 - k)); J = np.zeros((10, 3)); J[:, 0] = 1; J[N1, 1] = 1; J[N2, 2] = 1
    P1 = I10 - J @ np.linalg.inv(J.T @ J) @ J.T
    print('3.88(i): k = %d, off-diagonal entries of P_1:' % k, sorted({str(F(float(P1[i, j])).limit_denominator(500)) for i, j in itertools.combinations(range(10), 2)}))

# ---- 3.84 (a), (RI) and the Section 9 bullet on the test realizations ----
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations(); cnt = 0; half = []
for R in Rs:
    G = R.V.conj().T @ R.V; E = R.E; n = R.V.shape[0]
    for X, Z in itertools.permutations(range(3), 2):
        PX, PZ = R.Pi[X], R.Pi[Z]
        rec('Section 9: operator identity', PX @ (PZ @ E + E @ PZ) @ PX - (PX @ E @ E @ PX + PX @ PZ @ PX - PX / 4 - .75 * R.P))
        for x in R.I[X]:
            if R.c[x] < 1e-12: continue
            g = R.V[:, x]; Eg = E @ g; N = [z for z in R.I[Z] if abs(G[x, z]) > 1e-9]; f = R.c[N].sum(); cnt += 1
            D = 2 * ip(g, PZ @ Eg) - 4 * nz(PZ @ Eg) ** 2
            rec('(RI)', 3 * R.c[x] * (1 - 3 * f) - D - 4 * sum(abs(ip(R.V[:, z], Eg)) ** 2 for z in R.I[Z] if z not in N))
            rec('Section 9: Delta, first form', D - (nz(Eg) ** 2 + nz(PZ @ g) ** 2 - .25 - .75 * R.c[x] - 4 * nz(PZ @ Eg) ** 2))
            rec('Section 9: Delta, second form', D - (nz(PZ @ g) ** 2 - 3 * R.c[x] - 4 * nz(PZ @ Eg) ** 2))
        IX, IZ = [x for x in R.I[X] if R.c[x] > 1e-12], [z for z in R.I[Z] if R.c[z] > 1e-12]
        if len(IX) < 10 or len(IZ) < 10 or len(IX) < len(R.I[X]) or len(IZ) < len(R.I[Z]): continue
        ev = np.linalg.eigvalsh(PX @ (PZ - R.P) @ PX); ev = ev[ev > 1e-9]
        if ev.max() < 1 - 1e-9 and np.sum(np.abs(ev - .25) < 1e-9) >= len(IX) - 2:
            adj = np.abs(G[np.ix_(IX, IZ)]) > 1e-9; com = adj.astype(int) @ adj.T.astype(int)
            half.append((len(IX), len(IZ), int(max(adj.sum(0).max(), adj.sum(1).max())), int(np.sum(np.triu(com == 0, 1)))))
show('(RI) and Section 9: %d realizations, %d event-context pairs' % (len(Rs), cnt))
print('3.84(a): ordered pairs with the hypothesis (|X|, |Y|, maximum degree, pairs without a common neighbour):', half)
