# Referee: direct adversarial search for K2-X0COL(ii) without using the derived inequality.
# Unknowns: r (complex), f0 = f_x0 (|f0|^2 <= 3), u = u_y in (0,1/4). The X_0 equation of a in N_0 with d_a = 1:
#   c_y (3 + r conj f_y) = 1/2 + (3 + r conj f0)/12,  c_y = (1-u)/9  =>  w := r conj f_y is determined;
#   feasible iff |w| <= |r| sqrt(9u/(1-u))  (|f_y|^2 <= rho_y, 3.101(a)).  Objective: c_a (3 + Re(r conj f0)), c_a = 1/(9+|r|^2).
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(7)
def parts(x):
    rr, th, F, ph, uu = x
    r = rr * np.exp(1j * th); f0 = F * np.exp(1j * ph)
    return r, f0, uu
def feas_obj(x):
    r, f0, u = parts(x)
    cy = (1 - u) / 9
    w = (0.5 + (3 + r * np.conj(f0)) / 12) / cy - 3
    slack = abs(r) * np.sqrt(9 * u / (1 - u)) - abs(w)
    obj = (3 + (r * np.conj(f0)).real) / (9 + abs(r) ** 2)
    return obj, slack
best = -1
for _ in range(300000):
    x = [rng.exponential(3), rng.uniform(0, 2 * np.pi), np.sqrt(3) * np.sqrt(rng.uniform()), rng.uniform(0, 2 * np.pi), rng.uniform(1e-6, 0.25 - 1e-9)]
    o, sl = feas_obj(x)
    if sl >= 0 and o > best: best = o; bx = x
print("random search: best feasible c_a(3+W) =", best, "at r, theta, |f0|, phase, u =", np.round(bx, 4))
# local refinement with penalty
def pen(x):
    if not (0 < x[4] < 0.25 and 0 <= x[2] <= np.sqrt(3) and x[0] >= 0): return 10
    o, sl = feas_obj(x); return -o + 1e3 * max(0, -sl) ** 2
res = minimize(pen, bx, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 20000})
o, sl = feas_obj(res.x)
print("refined: c_a(3+W) =", o, "slack", sl, "x =", np.round(res.x, 5), " (1/6 =", 1 / 6, ")")
