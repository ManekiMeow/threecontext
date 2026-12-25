"""Referee: counterexample hunt for R2G-TAILBC. A*, B* 2-planes in C^4 with principal cosines k8, k9; Q a general complex
contraction on C^4 (0 <= Q <= 1); constraint 2 Re tr(P_A P_B Q) <= -1/4; D_BC >= 7/12 imposed; maximise min(D_AB, D_AC).
R2G-TAILBC(tau1) claims the maximum is < tau1 (smallest certified tau1 = 0.5125)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1); reps = int(sys.argv[2]) if len(sys.argv) > 2 else 20
tn = lambda M: np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()
def unp(v):
    t8, t9 = v[0], v[1]
    A = np.zeros((4, 2), complex); B = np.zeros((4, 2), complex)
    A[0, 0], A[1, 0], A[2, 1], A[3, 1] = np.cos(t8), np.sin(t8), np.cos(t9), np.sin(t9)
    B[0, 0], B[1, 0], B[2, 1], B[3, 1] = np.cos(t8), -np.sin(t8), np.cos(t9), -np.sin(t9)
    M = (v[2:18] + 1j * v[18:34]).reshape(4, 4); Uq = np.linalg.qr(M)[0]
    lam = 0.5 + 0.5 * np.tanh(v[34:38]); Q = Uq @ np.diag(lam) @ Uq.conj().T
    return A, B, Q
def D(v):
    A, B, Q = unp(v); PA, PB = A @ A.conj().T, B @ B.conj().T
    return np.array([tn(A.conj().T @ PB @ A - np.eye(2) / 4), tn(A.conj().T @ Q @ A - np.eye(2) / 4), tn(B.conj().T @ Q @ B - np.eye(2) / 4),
                     2 * np.trace(PA @ PB @ Q).real])
best = None
for r in range(reps):
    x0 = np.concatenate([rng.uniform(0, np.pi / 4, 2), rng.normal(size=32), rng.normal(size=4) * 2, [0.4]])
    cons = [{"type": "ineq", "fun": lambda x: -0.25 - D(x[:-1])[3]}, {"type": "ineq", "fun": lambda x: D(x[:-1])[2] - 7 / 12},
            {"type": "ineq", "fun": lambda x: D(x[:-1])[0] - x[-1]}, {"type": "ineq", "fun": lambda x: D(x[:-1])[1] - x[-1]}]
    try:
        res = minimize(lambda x: -x[-1], x0, constraints=cons, method="SLSQP", options={"maxiter": 500, "ftol": 1e-12})
    except Exception:
        continue
    d = D(res.x[:-1])
    if d[3] <= -0.25 + 1e-8 and d[2] >= 7 / 12 - 1e-8:
        val = min(d[0], d[1])
        if best is None or val > best[0]: best = (val, np.round(d, 5))
print("hunt (seed %s, %d starts): max min(D_AB, D_AC) with D_BC >= 7/12 = %s" % (sys.argv[1] if len(sys.argv) > 1 else 1, reps, best))
