"""Referee check of SEV-R19: explicit real basis of R' in d = 19 (x = 10, dim R' = 2), and the general reality of the
tail data (l_perp, b', C') for wider tails (Gram matrix of (l_perp, b', P_C' l_perp, P_C' b') real after rephasing b')."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ref_synth import build, proj, unit
rng = np.random.default_rng(77)
wim = 0.0; amin = 9; amax = -9; cl_max = -9
for rep in range(40):
    M = build(10, 2, rng)
    lp, bp, cp = M['lperp'], M['bp'], M['Cp'][0]
    bp = bp * np.vdot(bp, lp) / abs(np.vdot(bp, lp))          # <l_perp|b'> > 0
    cp = cp * np.vdot(cp, bp) / abs(np.vdot(cp, bp))          # <b'|c'> > 0
    cl = np.vdot(cp, lp); cl_max = max(cl_max, cl.real); wim = max(wim, abs(cl.imag))
    e = unit(lp); Rp = M['Rp']
    # f: unit vector in R' orthogonal to e, rephased so that <f|b'> >= 0
    f = Rp[0] - np.vdot(e, Rp[0]) * e
    if np.linalg.norm(f) < 1e-6: f = Rp[1] - np.vdot(e, Rp[1]) * e
    f = unit(f); ph = np.vdot(f, bp); f = f * ph / abs(ph)
    cb = np.array([np.vdot(e, bp), np.vdot(f, bp)]); cc = np.array([np.vdot(e, cp), np.vdot(f, cp)])
    wim = max(wim, np.abs(cb.imag).max(), np.abs(cc.imag).max())
    a = np.arctan2(cb[1].real, cb[0].real); amin = min(amin, a); amax = max(amax, a)
    rec = np.linalg.norm(bp - cb[0] * e - cb[1] * f) + np.linalg.norm(cp - cc[0] * e - cc[1] * f)
    wim = max(wim, rec)
print('d = 19: max imaginary part of coordinates of b\', c\' in (e, f) and reconstruction error: %.2e' % wim)
print('angle a of b\' in (e,f): [%.4f, %.4f] (pi/2 = %.4f); max <c\'|l_perp> = %.4f (< 0)' % (amin, amax, np.pi / 2, cl_max))
wg = 0.0
for (x, k) in [(10, 3), (10, 4), (11, 3), (11, 4), (12, 4), (12, 5)]:
    for rep in range(10):
        M = build(x, k, rng)
        lp, bp = M['lperp'], M['bp']; PCp = proj(M['Cp'])
        bp = bp * np.vdot(bp, lp) / abs(np.vdot(bp, lp))
        V = np.column_stack([lp, bp, PCp @ lp, PCp @ bp]); Gm = V.conj().T @ V
        wg = max(wg, np.abs(Gm.imag).max())
print('wider tails: max |Im Gram(l_perp, b\', P_C\'l_perp, P_C\'b\')| after rephasing b\': %.2e' % wg)
