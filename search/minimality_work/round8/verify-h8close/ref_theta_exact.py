# Referee remark: the sharp constant in COLB.  chi conj(phi) b = s chi A B + chi^2 B^2 (A,B real after rephasing),
# u = A^2 + B^2 + 4 s chi A B.  theta_ex(s,chi) = top root of det(M - lam G) = 0:
# lam^2 (1 - 4 s^2 chi^2) - lam chi^2 (1 - 2 s^2) - s^2 chi^2/4 = 0.
import numpy as np
def th_ex(s, chi):
    a = 1 - 4 * s * s * chi * chi; b = -chi * chi * (1 - 2 * s * s); c = -s * s * chi * chi / 4
    return (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)
def th_star(s, chi):
    return chi * (s / 2 + chi) / (1 + 2 * s * chi) if chi <= .5 else 0.25 + (chi * chi - .25) / (1 - 2 * s * chi)
# cross-check with generalized eigenvalues
rng = np.random.default_rng(3); mx = 0
for _ in range(2000):
    s = rng.uniform(0, 1); chi = rng.uniform(0, np.sqrt(1 - s * s))
    if 1 - 2 * s * chi < 1e-3: continue
    M = np.array([[0, s * chi / 2], [s * chi / 2, chi * chi]]); G = np.array([[1, 2 * s * chi], [2 * s * chi, 1]])
    L = np.linalg.cholesky(G); Li = np.linalg.inv(L); ev = np.linalg.eigvalsh(Li @ M @ Li.T).max()
    mx = max(mx, abs(ev - th_ex(s, chi)), 0); assert th_ex(s, chi) <= th_star(s, chi) + 1e-12
print("closed form vs eig max diff", mx)
# chi threshold: sup over s in (0, sqrt(1-chi^2)) of theta_ex < 1/6
for chi in np.arange(0.30, 0.42, 0.01):
    ss = np.linspace(1e-4, np.sqrt(1 - chi * chi) - 1e-6, 20001)
    ss = ss[1 - 2 * ss * chi > 1e-6]
    print("chi = %.2f  sup_s theta_ex = %.5f  sup_s theta* = %.5f" % (chi, th_ex(ss, chi).max(), th_star(ss, chi).max()))
