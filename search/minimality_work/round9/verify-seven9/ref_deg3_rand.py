"""Referee: random test of the S9-DEG3 chain at type level (own code). For u_c in (0, u0) (u0 = positive root of
160u^2 + 115u - 32), any u_b1..3 >= 0 with sum <= 9u_c/(4(1-u_c)) must give sum g(u_b) > 1 + 2u_c; and at u_c = u0 the
bound is attained (equal u_b). Also: positive root value."""
import numpy as np
rng = np.random.default_rng(3)
g = lambda u: (4 + 5 * u) / (4 + 32 * u)
u0 = (-115 + np.sqrt(115 ** 2 + 4 * 160 * 32)) / 320
print('positive root u0 =', u0, ' (claimed "about 0.2148")')
worst = np.inf
for _ in range(200000):
    uc = rng.uniform(0, u0); cap = 9 * uc / (4 * (1 - uc))
    w = rng.dirichlet([1, 1, 1]) * cap * rng.uniform(0, 1) ** 0.2
    worst = min(worst, g(w).sum() - (1 + 2 * uc))
print('min over samples of sum g(u_b) - (1 + 2u_c) for u_c < u0:', worst, '(must be > 0)')
uc = u0; v = 3 * uc / (4 * (1 - uc)); print('at u_c = u0 with equal u_b = 3u/(4(1-u)): 3g - (1+2u) =', 3 * g(v) - (1 + 2 * uc))
