"""Guidance only: maximize min over the three tail pairs of tr|Y| = sum |k^2 - 1/4| (two tail cosines per pair)
subject to tr(P_A P_B P_C) = -1/8, over three subspaces A_R, B_R (dim 2), C_R (dim k) of C^n (real or complex)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
n, k, cplx, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
dims = [2, 2, k]
def unpack(v):
    out = []; i = 0
    for dm in dims:
        m = n * dm
        X = v[i:i + m].reshape(n, dm); i += m
        if cplx: X = X + 1j * v[i:i + m].reshape(n, dm); i += m
        Q, _ = np.linalg.qr(X); out.append(Q)
    return out
def P(Q): return Q @ Q.conj().T
def trY(Q1, Q2):
    sv = np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False)[:2]
    return np.abs(sv ** 2 - 0.25).sum()
def pairs(v):
    A, B, C = unpack(v); return [trY(A, B), trY(A, C), trY(B, C)]
def trip(v):
    A, B, C = unpack(v); t = np.trace(P(A) @ P(B) @ P(C)); return np.array([t.real + 1 / 8, t.imag])
nv = sum(n * dm for dm in dims) * (2 if cplx else 1)
best = None
for rep in range(6):
    x0 = np.concatenate([rng.normal(size=nv), [0.3]])
    cons = [{'type': 'eq', 'fun': lambda x: trip(x[:-1])[:(2 if cplx else 1)]}]
    for j in range(3):
        cons.append({'type': 'ineq', 'fun': (lambda x, j=j: pairs(x[:-1])[j] - x[-1])})
    res = minimize(lambda x: -x[-1], x0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-10})
    x = res.x; val = min(pairs(x[:-1])); feas = np.abs(trip(x[:-1])).max()
    if feas < 1e-8 and (best is None or val > best[0]): best = (val, [round(p, 4) for p in pairs(x[:-1])])
print("n=%d k=%d complex=%d: best min_pairs tr|Y| = %s" % (n, k, cplx, best))
