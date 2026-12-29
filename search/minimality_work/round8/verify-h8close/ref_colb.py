# Referee: COLB as a quadratic-form inequality in real (A, B) (common phase removed), all admissible (nu, chi):
# chi*Phi*B = u/4 - A^2/4 - (1/4 - chi^2) B^2 <= theta* u,  u = A^2 + B^2 + 4 s chi A B, s = sqrt(nu), s^2 + chi^2 <= 1.
import numpy as np
rng = np.random.default_rng(12345)
worst = {"le": -np.inf, "gt": -np.inf}; worst_id = -np.inf
for _ in range(200000):
    s = rng.uniform(0, 1); chi = rng.uniform(0, np.sqrt(max(1 - s * s, 0)))
    if 1 - 2 * s * chi < 1e-6: continue
    A, B = rng.normal(size=2) * rng.exponential(1, size=2)
    u = A * A + B * B + 4 * s * chi * A * B
    Phi = s * A + chi * B
    lhs = chi * Phi * B
    worst_id = max(worst_id, abs(lhs - (u / 4 - A * A / 4 - (0.25 - chi * chi) * B * B)))
    if chi <= 0.5:
        th = chi * (s / 2 + chi) / (1 + 2 * s * chi); key = "le"
    else:
        th = 0.25 + (chi * chi - 0.25) / (1 - 2 * s * chi); key = "gt"
    worst[key] = max(worst[key], (lhs - th * u) / (A * A + B * B))
print("identity residual max:", worst_id)
print("max (lhs - theta* u)/|t|^2  chi<=1/2:", worst["le"], "  chi>1/2:", worst["gt"])
# sharpness: theta* attained? for chi<=1/2 the bound is tight iff A=0 direction is top eigvec... report sup ratio
def supratio(s, chi):
    M1 = np.array([[0.0, s * chi / 2], [s * chi / 2, chi * chi]])  # lhs as quadratic form: u/4 - A^2/4 - (1/4-chi^2)B^2
    Gm = np.array([[1, 2 * s * chi], [2 * s * chi, 1]])
    L = np.linalg.cholesky(Gm); Li = np.linalg.inv(L)
    return np.linalg.eigvalsh(Li @ M1 @ Li.T).max()
for s, chi in [(0.5, 0.3), (0.9, 0.2), (0.3, 0.45), (0.2, 0.6)]:
    th = chi * (s / 2 + chi) / (1 + 2 * s * chi) if chi <= .5 else 0.25 + (chi * chi - 0.25) / (1 - 2 * s * chi)
    print("s=%.2f chi=%.2f  exact sup lhs/u = %.6f   theta* = %.6f" % (s, chi, supratio(s, chi), th))
