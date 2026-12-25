"""Referee re-check of SEV3-H0 (numerical claim): exact-trine (A_R, B_R) in C^6 and a 2-dim C_R with
tr(P_A P_B P_C) = -1/8 (complex) and min(theta_AC, theta_BC) about 0.5728. Own parametrisation (QR), own seeds;
the final point is re-evaluated with projector algebra (eigenvalues of P_A P_C P_A) and then polished by Newton steps on
the two constraint equations to residual ~1e-15, to show an exact nearby point exists with the same tail numbers."""
import os; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(777)
n = 6
e = np.eye(n, dtype=complex)
A = e[:, :2]; B = .5 * e[:, :2] + np.sqrt(3) / 2 * e[:, 2:4]
PA = A @ A.conj().T; PB = B @ B.conj().T
def Cq(p):
    M = (p[:12] + 1j * p[12:]).reshape(n, 2); q, r = np.linalg.qr(M); return q
def theta(P1, Q2):          # P1 projector of a 2-dim space (given by basis Q1), Q2 basis of the other space
    return None
def th(Q1, Q2):
    M = Q1.conj().T @ (Q2 @ Q2.conj().T) @ Q1
    return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2) - .25).sum()
def tri(Q):
    return np.trace(PA @ PB @ Q @ Q.conj().T) + 1 / 8
best = None
for t in range(25):
    p0 = rng.normal(size=24)
    cons = [{'type': 'eq', 'fun': lambda p: np.array([tri(Cq(p)).real, tri(Cq(p)).imag])}]
    r = minimize(lambda p: -min(th(A, Cq(p)), th(B, Cq(p))), p0, constraints=cons, method='SLSQP',
                 options={'maxiter': 600, 'ftol': 1e-13})
    Q = Cq(r.x)
    if abs(tri(Q)) < 1e-8 and (best is None or -r.fun > best[0]): best = (-r.fun, r.x.copy())
val, p = best
# Newton polish on the 2 real constraint equations (least-norm steps)
def F(p):
    v = tri(Cq(p)); return np.array([v.real, v.imag])
for it in range(20):
    f = F(p); J = np.zeros((2, 24)); h = 1e-7
    for i in range(24):
        dp = np.zeros(24); dp[i] = h; J[:, i] = (F(p + dp) - F(p - dp)) / (2 * h)
    p = p - J.T @ np.linalg.solve(J @ J.T, f)
Q = Cq(p)
print("SLSQP best min(theta_AC, theta_BC) = %.6f" % val)
print("after Newton polish: |tr(PA PB PC) + 1/8| = %.1e" % abs(tri(Q)))
MAB = A.conj().T @ PB @ A; print("squared cosines (A,B):", np.round(np.linalg.eigvalsh(MAB), 12), " theta_AB = %.1e" % th(A, B))
for nm, Q1 in (("A", A), ("B", B)):
    M = Q1.conj().T @ (Q @ Q.conj().T) @ Q1
    print("squared cosines (%s,C):" % nm, np.round(np.sort(np.linalg.eigvalsh(M))[::-1], 6), " theta = %.6f" % th(Q1, Q))
print("theta sum = %.4f (<= 1.86), min of three = %.4f (< 0.54)" % (th(A, B) + th(A, Q) + th(B, Q), min(th(A, B), th(A, Q), th(B, Q))))
