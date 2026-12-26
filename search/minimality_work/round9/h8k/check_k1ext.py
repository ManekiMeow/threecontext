r"""round9/h8k: algebra check for K1-EXTREME (k = 1, every a in A_0 has exactly one X_1-neighbour).
For x in X_1 with N_A(x) = {a1} u G_x, twins a in G_x (y_a = s_a (3, r_x), r_x = kappa_x/conj(f_x), kappa_x = 1/(4c_x) - 3)
of total mass m: (C) sum y_a y_a^* xt_x = (3 s_x, sqrt(nu) a_x) forces m = 8c_x/3 and sqrt(nu) a_x = (2/3) s_x r_x; with g_x
twins of mass c' = 1/(9 + rho'), rho' = |r_x|^2: rho' = 3 g_x/(8 c_x) - 9, and sum_{X_1} c_x rho'_x = 3/8 when
sum g = 9, sum c = 1/3.  Also: the partitions of 9 into four positive parts compatible with c_x < min(1/9, g_x/24),
sum c_x = 1/3."""
import numpy as np
from itertools import combinations_with_replacement
rng = np.random.default_rng(92)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
for trial in range(2000):
    c = rng.uniform(1e-3, 1 / 9); s = np.sqrt(c); kap = 1 / (4 * c) - 3
    phi = np.sqrt(1 - 9 * c) * rng.uniform(0.05, 1) * np.exp(2j * np.pi * rng.uniform()); f = phi / s
    r = kap / np.conj(f); m = 8 * c / 3; xt = np.array([s, phi])
    y1 = np.array([1, 0]); v = np.array([3, r])
    lhs = np.outer(y1, y1) @ xt + m * np.outer(v, v.conj()) @ xt
    rec("(C) first component - 3 s_x", abs(lhs[0] - 3 * s))
    rec("(C) second component - (2/3) s_x r_x", abs(lhs[1] - 2 / 3 * s * r))
    g = int(rng.integers(1, 7)); rho = 3 * g / (8 * c) - 9
    if rho > 0: rec("g twins of mass 1/(9+rho') total 8c/3", abs(g / (9 + rho) - m))
# sum c rho' = 3/8
for trial in range(1000):
    gs = rng.multinomial(5, [.25] * 4) + 1; cs = rng.dirichlet(np.ones(4)) / 3
    rec("sum_{X_1} c_x rho'_x - 3/8 (sum g = 9, sum c = 1/3)", abs((cs * (3 * gs / (8 * cs) - 9)).sum() - 3 / 8))
feas = []
for p in combinations_with_replacement(range(1, 7), 4):
    if sum(p) != 9: continue
    cap = sum(min(1 / 9, g / 24) for g in p)
    print("partition", sorted(p, reverse=True), "sum of caps %.4f" % cap, "feasible" if cap > 1 / 3 else "infeasible")
for k, v in W.items(): print("  %-72s max %.2e (%d)" % (k, v[0], v[1]))
# K1-EXTREME chain: cross_x = 4 Re(conj(P)(phi - P)), P = sqrt(nu) a_x = (2/3) s_x r_x, phi_x = s_x kappa_x r_x/rho'_x,
# equals (2/3)(1 - g_x + 12 c_x); sum over X_1 = -2/3; then sum_{X_1}|t|^2 = 5/3 > 3/2 >= 2 - 1/(1 + 2 sqrt(nu) chi).
W2 = {}
for trial in range(3000):
    gs = np.array([3, 2, 2, 2]) if trial % 2 else np.array([3, 3, 2, 1])
    caps = np.minimum(1 / 9, gs / 24)
    while True:
        cs = caps * rng.uniform(0.5, 1, 4)
        if cs.sum() > 1 / 3: cs = cs * (1 / 3) / cs.sum(); break
    if (cs >= caps).any(): continue
    tot = 0
    for c, g in zip(cs, gs):
        s = np.sqrt(c); kap = 1 / (4 * c) - 3; rho = 3 * g / (8 * c) - 9
        r = np.sqrt(rho) * np.exp(2j * np.pi * rng.uniform()); P = 2 / 3 * s * r; phi = s * kap * r / rho
        cr = 4 * (np.conj(P) * (phi - P)).real; tot += cr
        rec("K1-EXT: cross_x - (2/3)(1 - g + 12c)", abs(cr - 2 / 3 * (1 - g + 12 * c)))
        rec("K1-EXT: r conj... check conj(r) f = kappa", abs(np.conj(r) * phi / s - kap))
    rec("K1-EXT: sum_{X_1} cross + 2/3", abs(tot + 2 / 3))
for k, v in W.items():
    if k.startswith("K1-EXT"): print("  %-72s max %.2e (%d)" % (k, v[0], v[1]))
