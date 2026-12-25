"""Referee spot check of SEV3-MT at (k, t) = (2, 0.10) with warm starts near an exact-trine (A_R, B_R) (own code)."""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(99); n = 6; k = 2; t = 0.10
def Q(p, o, m):
    M = (p[o:o + n * m] + 1j * p[o + n * m:o + 2 * n * m]).reshape(n, m); return np.linalg.qr(M)[0]
def tl(p): return Q(p, 0, 2), Q(p, 4 * n, 2), Q(p, 8 * n, k)
def th(Q1, Q2):
    M = Q1.conj().T @ Q2 @ Q2.conj().T @ Q1; return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2) - .25).sum()
def tri(A, B, C):
    v = np.trace(A @ A.conj().T @ B @ B.conj().T @ C @ C.conj().T) + 1 / 8; return np.array([v.real, v.imag])
def pack(A, B, C):
    return np.concatenate([A.real.ravel(), A.imag.ravel(), B.real.ravel(), B.imag.ravel(), C.real.ravel(), C.imag.ravel()])
e = np.eye(n, dtype=complex); A0 = e[:, :2]; B0 = .5 * e[:, :2] + np.sqrt(3) / 2 * e[:, 2:4]
best = -1; rec = None
for it in range(10):
    C0 = rng.normal(size=(n, k)) + 1j * rng.normal(size=(n, k))
    p0 = pack(A0, B0, C0) + 0.05 * rng.normal(size=8 * n + 2 * n * k)
    cons = [{'type': 'eq', 'fun': lambda p: tri(*tl(p))}, {'type': 'ineq', 'fun': lambda p: t - th(*tl(p)[:2])}]
    r = minimize(lambda p: -min(th(tl(p)[0], tl(p)[2]), th(tl(p)[1], tl(p)[2])), p0, constraints=cons, method='SLSQP',
                 options={'maxiter': 500})
    A, B, C = tl(r.x)
    print('  run', it, 'residual %.1e thAB %.4f min %.4f' % (np.abs(tri(A, B, C)).max(), th(A, B), min(th(A, C), th(B, C))), flush=True)
    if np.abs(tri(A, B, C)).max() < 1e-6 and th(A, B) <= t + 1e-6:
        v = min(th(A, C), th(B, C))
        if v > best: best = v; rec = (th(A, B), th(A, C), th(B, C), np.abs(tri(A, B, C)).max())
print("k=2 t=0.10 (warm starts): best", round(best, 4), rec)
