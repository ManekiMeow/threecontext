"""Guidance only (local optimisation, not a proof): maximise min over a chosen list of pairs of
tr|Y_XY| = sum over the two principal cosines of |k^2-1/4|, for A,B (dim 2), C (dim k) in R^n/C^n with tr(P_A P_B P_C) = -1/8.
usage: opt_two.py n k cplx seed reps pairs(e.g. AB,AC)"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
n, k, cplx, seed, reps = [int(v) for v in sys.argv[1:6]]; which = sys.argv[6].split(',')
dims = dict(A=2, B=2, C=k); rng = np.random.default_rng(seed)
def unpack(v):
    out = {}; i = 0
    for nm in 'ABC':
        dm = dims[nm]; m = n * dm; X = v[i:i + m].reshape(n, dm); i += m
        if cplx: X = X + 1j * v[i:i + m].reshape(n, dm); i += m
        out[nm] = np.linalg.qr(X)[0]
    return out
def cos2(Q1, Q2): return np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False)[:2]
def D(Q1, Q2): return np.abs(cos2(Q1, Q2) ** 2 - 0.25).sum()
def trip(v):
    q = unpack(v); t = np.trace(q['A'] @ (q['A'].conj().T @ q['B']) @ (q['B'].conj().T @ q['C']) @ q['C'].conj().T); return [t.real + 1 / 8, t.imag]
nv = sum(n * d for d in dims.values()) * (2 if cplx else 1); best = None
for rep in range(reps):
    x0 = np.concatenate([rng.normal(size=nv), [0.3]])
    cons = [{'type': 'eq', 'fun': lambda x: np.array(trip(x[:-1])[:(2 if cplx else 1)])}]
    for w in which: cons.append({'type': 'ineq', 'fun': (lambda x, w=w: D(unpack(x[:-1])[w[0]], unpack(x[:-1])[w[1]]) - x[-1])})
    r = minimize(lambda x: -x[-1], x0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-11})
    q = unpack(r.x[:-1]); val = min(D(q[w[0]], q[w[1]]) for w in which); feas = max(abs(t) for t in trip(r.x[:-1]))
    if feas < 1e-7 and (best is None or val > best[0]): best = (val, q)
val, q = best
print("n=%d k=%d cplx=%d pairs=%s  max-min = %.5f | cos AB %s AC %s BC %s" % (n, k, cplx, which, val,
   np.round(cos2(q['A'], q['B']), 4), np.round(cos2(q['A'], q['C']), 4), np.round(cos2(q['B'], q['C']), 4)))
