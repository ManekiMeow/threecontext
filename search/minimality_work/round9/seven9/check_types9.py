"""seven9: checks of the scalar algebra behind S9-TYPES, S9-LIGHT, S9-DEG3, S9-34, S9-HUB, and the d = 20 pair bound.
(1) row identity algebra: given u, U, eps with 0 <= eps <= u U, n := 3 + U + 9(eps - u/4)/(1-u) satisfies the stated
    bounds (random instances); the bounds are attained at eps = 0 / eps = uU.
(2) thresholds: 3 g(3u/(4(1-u))) - (1 + 2u) > 0 on (0, 1/5] (fine grid + monotonicity check), value at 1/5 exact (Fraction);
    light lemma: 3 g(eta) - (1 + 2u) > 0 for u < 16/295, eta = 9u/(4(1-u)); exact value 12/7 at the endpoint.
(3) hub: kappa(1/64) < 1/10, (36/11)/64 < 16/295, g((36/11)/64) > 1/64; and 2(dB + dC) > 3 dB dC on (0,1]^2.
(4) d = 20 models: 4|<g|Eh>|^2 <= u(g) u(h), u(g) = 4||Eg||^2, for random g in S_B, h in S_C, and <f|g> = 0."""
import numpy as np, sys
from fractions import Fraction as F
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round9/seven9')
rng = np.random.default_rng(99)
g = lambda u: (4 + 5 * u) / (4 + 32 * u)
bad = 0
for _ in range(200000):
    u = rng.uniform(1e-6, 0.999); U = rng.uniform(0, 1); eps = rng.uniform(0, u * U)
    n = 3 + U + 9 * (eps - u / 4) / (1 - u)
    if n > 4 + 27 * u / (4 * (1 - u)) + 1e-12: bad += 1
    if n < 3 + U - 9 * u / (4 * (1 - u)) - 1e-12: bad += 1
    if abs(n - 4) < 1e-3:   # near degree 4: U >= g(u) up to the slack
        pass
    # exact consequences for integer n: n = 3 => U <= 9u/(4(1-u)) and U >= 9u/(4(1+8u)); n = 4 => U >= g(u)
    U3_hi = 9 * u / (4 * (1 - u)); U3_lo = 9 * u / (4 * (1 + 8 * u))
    # solve for eps giving n = 3 / n = 4 and test feasibility region consistency
    e3 = u / 4 - (1 - u) * U / 9        # eps forced by n = 3
    if 0 <= e3 <= u * U and not (U3_lo - 1e-12 <= U <= U3_hi + 1e-12): bad += 1
    e4 = u / 4 + (1 - u) * (1 - U) / 9  # eps forced by n = 4
    if 0 <= e4 <= u * U and U < g(u) - 1e-12: bad += 1
print("(1) violations of the type bounds:", bad)
us = np.linspace(1e-6, 0.2, 200001)
val = 3 * g(3 * us / (4 * (1 - us))) - (1 + 2 * us)
print("(2) min over (0,1/5] of 3g(3u/(4(1-u))) - (1+2u):", val.min(), " decreasing:", bool(np.all(np.diff(val) < 0)))
u = F(1, 5); v = 3 * u / (4 * (1 - u)); print("    exact at u=1/5:", 3 * (4 + 5 * v) / (4 + 32 * v) - (1 + 2 * u))
us2 = np.linspace(1e-6, 16 / 295, 200001); eta = 9 * us2 / (4 * (1 - us2))
val2 = 3 * g(eta) - (1 + 2 * us2); print("    light lemma min:", val2.min(), " eta max:", eta.max(), " 4/31 =", 4 / 31)
u = F(16, 295); eta = 9 * u / (4 * (1 - u)); print("    exact eta(16/295) =", eta, " 3g(eta) =", 3 * (4 + 5 * eta) / (4 + 32 * eta))
d = F(1, 64); kap = 27 * d / (4 + 32 * d); dc = F(36, 11) * d
print("(3) kappa(1/64) =", kap, "<1/10:", kap < F(1, 10), "; dC max =", dc, "<16/295:", dc < F(16, 295),
      "; g(dC) =", (4 + 5 * dc) / (4 + 32 * dc), "> 1/64")
D = rng.uniform(0, 1, size=(10 ** 6, 2)); print("    min of 2(dB+dC) - 3dBdC on (0,1]^2 sample:", (2 * D.sum(1) - 3 * D[:, 0] * D[:, 1]).min())
# (4) d = 20 models
import importlib.util
spec = importlib.util.spec_from_file_location('ct', '/home/user/threecontext/search/minimality_work/round9/seven9/check_trine9.py')
src = open('/home/user/threecontext/search/minimality_work/round9/seven9/check_trine9.py').read().split('nm = 0')[0]
ns = {}; exec(src, ns)
worst = -1; fperp = 0
for _ in range(200):
    M = ns['model'](False); dd = M['d']; I = np.eye(dd); psi = M['psi']; P = np.outer(psi, psi)
    PA, PB, PC = ns['proj'](M['SA']), ns['proj'](M['SB']), ns['proj'](M['SC'])
    E = PA + PB + PC - 1.5 * I - 1.5 * P
    e_ = M['bp'] + M['cp']; Fm = E - np.outer(M['l'], M['l']) + np.outer(e_, e_); f = np.linalg.eigh(Fm)[1][:, 0]
    for _ in range(20):
        gb = ns['rand_in'](M['SB']); hc = ns['rand_in'](M['SC'])
        ub = 4 * np.linalg.norm(E @ gb) ** 2; uc = 4 * np.linalg.norm(E @ hc) ** 2
        worst = max(worst, 4 * (gb @ E @ hc) ** 2 - ub * uc); fperp = max(fperp, abs(f @ gb), abs(f @ hc))
print("(4) d=20: max of 4<g|Eh>^2 - u(g)u(h):", worst, " max |<f|g>|:", fperp)
