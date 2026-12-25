"""Synthetic check of the 2x2 algebra of R1-DEG4(3) and R1-DEG1: random unit y_a = (3 s_a, lambda_a) (|lambda_a|^2 = u_a,
9 c_a = 1 - u_a), random subset N, M = Lambda_N - diag(3,1); choose s_w > 0, phi_w from row 1, delta from row 2."""
import numpy as np
rng = np.random.default_rng(1)
e4 = e1 = 0; viol = 0; cnt4 = cnt1 = 0
for trial in range(20000):
    n = rng.integers(1, 10)
    u = rng.dirichlet(np.ones(10))[:n] * rng.uniform(0.2, 1)       # u_a in (0,1), sum < 1
    s = np.sqrt((1 - u) / 9); lam = np.sqrt(u) * np.exp(2j * np.pi * rng.random(n))
    Lam = sum(np.outer([3 * s[i], lam[i]], np.conj([3 * s[i], lam[i]])) for i in range(n))
    M = Lam - np.diag([3, 1]); sw = rng.uniform(0.01, 1 / 3)
    if abs(M[0, 1]) < 1e-9: continue
    phi = -M[0, 0] * sw / M[0, 1]; x = np.array([sw, phi]); r = M @ x
    assert abs(r[0]) < 1e-12
    delta = r[1]; U = u.sum()
    if n >= 4:
        cnt4 += 1; K = (n - 3 - U) * (1 - U); T = np.sum(np.sqrt(u * (1 - u)))
        e4 = max(e4, abs(abs(delta) - sw * (abs(M[0, 1]) + K / abs(M[0, 1]))) / abs(delta))
        if abs(delta) ** 2 < 4 * sw ** 2 * K * (1 - 1e-12): viol += 1
        if abs(M[0, 1]) > T + 1e-12: viol += 1
        if T * T <= K and abs(delta) < sw * (T + K / T) * (1 - 1e-12): viol += 1
    if n == 1:
        cnt1 += 1; e1 = max(e1, abs(delta + 6 * sw * s[0] / np.conj(lam[0])) / abs(delta))
print("n>=4 cases", cnt4, "rel err of |delta| formula", e4, "violations", viol)
print("n=1 cases", cnt1, "rel err of delta = -6 s_w s_a / conj(lambda_a)", e1)
