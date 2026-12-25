"""Referee spot check of SEV3-MT (numerical): own parametrisation/seeds; m(t) lower bounds for (k, t) = (3, 0.25), (2, 0.10).
Values re-evaluated from projectors (eigenvalues of P_V P_V' P_V)."""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(4242); n = 6
def Q(p, o, m):
    M = (p[o:o + n * m] + 1j * p[o + n * m:o + 2 * n * m]).reshape(n, m); return np.linalg.qr(M)[0]
def tl(p, k): return Q(p, 0, 2), Q(p, 4 * n, 2), Q(p, 8 * n, k)
def th(Q1, Q2):
    M = Q1.conj().T @ Q2 @ Q2.conj().T @ Q1; return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2) - .25).sum()
def tri(A, B, C):
    v = np.trace(A @ A.conj().T @ B @ B.conj().T @ C @ C.conj().T) + 1 / 8; return np.array([v.real, v.imag])
for (k, t) in [(3, 0.25), (2, 0.10)]:
    best = -1
    for it in range(8):
        p0 = rng.normal(size=8 * n + 2 * n * k)
        cons = [{'type': 'eq', 'fun': lambda p: tri(*tl(p, k))}, {'type': 'ineq', 'fun': lambda p: t - th(*tl(p, k)[:2])}]
        r = minimize(lambda p: -min(th(tl(p, k)[0], tl(p, k)[2]), th(tl(p, k)[1], tl(p, k)[2])), p0, constraints=cons,
                     method='SLSQP', options={'maxiter': 400})
        A, B, C = tl(r.x, k)
        if np.abs(tri(A, B, C)).max() < 1e-8 and th(A, B) <= t + 1e-8:
            v = min(th(A, C), th(B, C))
            if v > best: best = v; rec = (th(A, B), th(A, C), th(B, C), np.abs(tri(A, B, C)).max())
    print("k=%d t=%.2f: best min(theta_AC, theta_BC) = %.4f  (theta_AB, theta_AC, theta_BC, residual) = (%.4f, %.4f, %.4f, %.1e)"
          % ((k, t, best) + rec), flush=True)
