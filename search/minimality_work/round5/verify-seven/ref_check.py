"""Referee checks of SEV-BC1, SEV-EDGE, SEV-ROW, SEV-GD (operator), SEV-R19 on ref_synth.py configurations."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ref_synth import build, proj, unit, cr
rng = np.random.default_rng(2026)
W = {}
def rec(key, v): W[key] = max(W.get(key, 0.0), float(v))
def recmin(key, v): W[key] = min(W.get(key, 1e9), float(v))
def rand_in(S):
    return unit(sum(c * v for c, v in zip(cr(rng, len(S)), S)))
cases = [(10, 2), (10, 3), (10, 4), (11, 3), (11, 4), (12, 4), (12, 5)]
ncfg = 0
r19_imag = []; wide_imag = []
for (x, k) in cases:
    for rep in range(10):
        M = build(x, k, rng); ncfg += 1
        PA, PB, PC, P = M['PA'], M['PB'], M['PC'], M['P']; d = M['d']; I = np.eye(d)
        E = PA + PB + PC - 1.5 * I - 1.5 * P
        l, lperp, alpha, yN, zN = M['l'], M['lperp'], M['alpha'], M['yN'], M['zN']
        bp = M['bp']; ph = np.vdot(bp, lperp); bp = bp * ph / abs(ph); beta = np.vdot(bp, lperp).real
        Cp = M['Cp']; PCp = proj(Cp)
        rec('tr(PA PB PC) and tr(PA PC PB)', max(abs(np.trace(PA @ PB @ PC)), abs(np.trace(PA @ PC @ PB))))
        VA = np.column_stack(M['SA']); sv = np.linalg.svd(E @ VA, compute_uv=False)
        rec('rank(E|S_A) != 1', abs(int((sv > 1e-9).sum()) - 1)); rec('|El|^2-1/4', abs(np.linalg.norm(E @ l)**2 - .25))
        # (S6)
        rec('S6 <b|P_C l_perp> + 3a^2/(8beta)', abs(np.vdot(bp, PCp @ lperp) + 0.375 * alpha**2 / beta))
        # SEV-BC1 (a)
        nuBC = np.linalg.norm(PCp @ bp) ** 2
        Bb = np.outer(bp, bp.conj())
        rec('BC1(a)', np.abs(PB @ PC @ PB - (P + (PB - P - Bb) / 4 + nuBC * Bb)).max())
        recmin('min nu_BC', nuBC); recmin('min 1-nu_BC', 1 - nuBC)
        # (b)
        w = PCp @ bp
        rec('BC1(b)', np.abs(PC @ PB @ PC - (P + (PC - P - PCp) / 4 + np.outer(w, w.conj()))).max())
        if x == 10:
            cp = Cp[0]
            rec('BC1(b) x=10 form', np.abs(PC @ PB @ PC - (P + (PC - P - np.outer(cp, cp.conj())) / 4
                                                           + abs(np.vdot(bp, cp))**2 * np.outer(cp, cp.conj()))).max())
        # (c) principal cosines of (B', C')
        VB = np.linalg.qr(np.column_stack(M['SB'][1:]))[0]; VC = np.linalg.qr(np.column_stack(M['SC'][1:]))[0]
        cs = np.sort(np.linalg.svd(VB.conj().T @ VC, compute_uv=False))[::-1]
        nhalf = int(np.sum(np.abs(cs - 0.5) < 1e-8))
        rec('#cos 1/2 != 8 (nu_BC != 1/4)', abs(nhalf - 8))
        rest = [c for c in cs if abs(c - 0.5) > 1e-8]
        rec('9th cos - sqrt(nu_BC)', abs(rest[0] - np.sqrt(nuBC)))
        rec('#cos > 1e-9 != 9', abs(int(np.sum(cs > 1e-9)) - 9))
        rec('S_B cap S_C != C psi (max cos)', max(0, cs[0] - (1 - 1e-9)))
        # GP8 identity on a random event basis of S_B with s_b > 0
        VB0 = np.linalg.qr(np.column_stack(M['SB']))[0]
        Uu = np.linalg.qr(cr(rng, 100).reshape(10, 10))[0]
        G = VB0 @ Uu
        sv_ = G.conj().T @ M['psi']; G = G * (sv_ / abs(sv_))[None, :]
        s = (G.conj().T @ M['psi']).real; y = G.T @ bp.conj()   # y_b = <b'|g_b>
        Mgram = G.conj().T @ PC @ G
        pred = 0.75 * np.outer(s, s) + (nuBC - 0.25) * np.outer(y.conj(), y)
        off = ~np.eye(10, dtype=bool)
        rec('Gram (b,b\'\') entry', np.abs((Mgram - pred)[off]).max())
        rec('sum s_b y_b = 0, sum|y|^2 = 1', max(abs(np.dot(s, y)), abs(np.sum(abs(y)**2) - 1)))
        # SEV-EDGE, SEV-ROW
        eC = PCp @ bp - bp / 2
        nuC = np.linalg.norm(PC @ l) ** 2
        gam = beta + 0.75 * alpha**2 / beta; dlt = beta - 0.75 * alpha**2 / beta
        for _ in range(5):
            g = rand_in(M['SB']); lam = np.vdot(l, g); yy = np.vdot(bp, g); xx = np.vdot(yN, g)
            rec('EDGE: Eg = lam l + y e_C', np.abs(E @ g - lam * l - yy * eC).max())
            rec('EDGE: lam = (r3/2)a x + beta y', abs(lam - (np.sqrt(3) / 2 * alpha * xx + beta * yy)))
            gc = rand_in(M['SC'])
            rec('EDGE: <e_C|g_c> = <b\'|g_c>/2', abs(np.vdot(eC, gc) - np.vdot(bp, gc) / 2))
            rec('EDGE: 2<Eg|g_c>', abs(2 * np.vdot(E @ g, gc) - 2 * np.conj(lam) * np.vdot(l, gc) - np.conj(yy) * np.vdot(bp, gc)))
            Dl = 2 * np.vdot(g, PC @ E @ g) - 4 * np.linalg.norm(PC @ E @ g) ** 2
            form = (1 - 4 * nuC) * abs(lam)**2 - gam * np.conj(yy) * lam + 1.5 * alpha**2 / beta * (np.conj(yy) * lam).real
            rec('ROW: Delta(g) complex formula', abs(Dl - form))
            # GD closed form = Re Delta
            gd = np.linalg.norm(E @ g)**2 + np.linalg.norm(PC @ g)**2 - .25 - .75 * abs(np.vdot(M['psi'], g))**2 - 4 * np.linalg.norm(PC @ E @ g)**2
            rec('GD closed form = Re Delta(g)', abs(gd - Dl.real))
            rec('Re Delta = (1-4nuC)|lam|^2 - delta Re(conj y lam)', abs(Dl.real - ((1 - 4*nuC)*abs(lam)**2 - dlt * (np.conj(yy)*lam).real)))
            rec('ROW: <g_c|Eg> formula', abs(np.vdot(gc, E @ g) - (lam * np.conj(np.vdot(l, gc)) + yy * np.conj(np.vdot(bp, gc)) / 2)))
        # SEV-GD operator identity, all ordered pairs
        Pis = [PA, PB, PC]
        for X in range(3):
            for Z in range(3):
                if X == Z: continue
                PX, PZ = Pis[X], Pis[Z]
                rec('GD operator identity (synthetic)', np.abs(PX @ (PZ @ E + E @ PZ) @ PX - (PX @ E @ E @ PX + PX @ PZ @ PX - PX / 4 - 0.75 * P)).max())
        # SEV-R19: trace reality of words
        im = 0.0
        for _ in range(40):
            L = rng.integers(3, 9); word = rng.integers(0, 3, size=L)
            Mw = np.eye(d, dtype=complex)
            for t in word: Mw = Mw @ Pis[t]
            im = max(im, abs(np.trace(Mw).imag))
        (r19_imag if (x == 10 and k == 2) else wide_imag).append(im)
print('configurations:', ncfg)
for kk, v in W.items(): print('%-55s %.3e' % (kk, v))
print('d=19 (x=10,k=2): max |Im tr(word)| = %.3e over %d configs' % (max(r19_imag), len(r19_imag)))
print('other tails: max |Im tr(word)| = %.3e (median %.3e) over %d configs' % (max(wide_imag), np.median(wide_imag), len(wide_imag)))
