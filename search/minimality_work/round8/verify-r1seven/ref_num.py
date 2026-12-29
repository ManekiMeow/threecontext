"""Referee's reproduction of the numerical claims of R1-TAIL-NUM by dense grids + local refinement (own code).
x = 10 family: nu_C = 3a/4 + tau^2/nu and Gram condition g = a + tau^2/nu + (beta+tau)^2/(1-nu) <= 1 (exact family).
Relaxed (x = 11, 12): nu_C free in [3a/4 + tau^2/nu, min(1 - a/4 - (beta+tau)^2/(1-nu), 1 - nu_B)]."""
import numpy as np
from scipy.optimize import minimize
def fam(a, b, nu):
    tau = 3 * a / (8 * b); g = a + tau ** 2 / nu + (b + tau) ** 2 / (1 - nu)
    nB = 0.75 * a + b * b; lo = 0.75 * a + tau ** 2 / nu
    hi = np.minimum(1 - a / 4 - (b + tau) ** 2 / (1 - nu), 1 - nB)
    return tau, g, nB, lo, hi
def th(nX, a): return np.sqrt((nX - 0.25) ** 2 + 0.75 * a)
A = np.linspace(1e-4, 1 / 3, 161)[:, None, None]; B = np.linspace(1e-3, 1, 400)[None, :, None]
N = np.linspace(1e-3, 1 - 1e-3, 400)[None, None, :]
tau, g, nB, lo, hi = fam(A, B, N)
feas10 = (g <= 1) & (lo + nB <= 1); feasR = lo <= hi
tAB = th(nB, A); tBC = np.abs(N - 0.25)
tAC10 = th(lo, A)
def best(mask, val, name):
    v = np.where(mask, val, -np.inf); i = np.unravel_index(np.argmax(v), v.shape)
    print("%-48s grid max %.5f at a=%.4f beta=%.4f nu=%.4f" % (name, v[i], A.ravel()[i[0]], B.ravel()[i[1]], N.ravel()[i[2]]))
    return v[i], (A.ravel()[i[0]], B.ravel()[i[1]], N.ravel()[i[2]])
best(feas10, np.minimum(tAB, tBC), "x=10: min(thAB, thBC)")
best(feasR, np.minimum(tAB, tBC), "relaxed: min(thAB, thBC)")
best(feas10, np.minimum(np.minimum(tAB, tBC), tAC10), "x=10: min of three")
best(feas10, np.minimum(tAB, tAC10), "x=10: min(thAB, thAC)")
best(feas10, tAB + tAC10 + tBC, "x=10: sum of three")
# relaxed sum: best nu_C endpoint (convex in nu_C) -> max at lo or hi
tAC_lo = th(lo, A); tAC_hi = th(np.maximum(hi, lo), A)
best(feasR, tAB + np.maximum(tAC_lo, tAC_hi) + tBC, "relaxed: sum of three")
best(feasR, np.minimum(tAB, np.maximum(tAC_lo, tAC_hi)), "relaxed: min(thAB, thAC)")
for numin in (7 / 12, 0.658, 0.777):
    best(feasR & (N >= numin), tAB, "relaxed: thAB given nu >= %.4f" % numin)
    best(feas10 & (N >= numin), tAB, "x=10:    thAB given nu >= %.4f" % numin)
# local refinement of max min(thAB, thBC) for x = 10 (exact family), penalty-free SLSQP
def neg(z):
    a, b, nu = z; tau, g, nB, lo, hi = fam(a, b, nu); return -min(th(nB, a), abs(nu - 0.25))
cons = [{'type': 'ineq', 'fun': lambda z: 1 - fam(*z)[1]}]
bestv = 0
for s0 in [(0.18, 0.3, 0.62), (0.19, 0.29, 0.62), (0.17, 0.31, 0.621)]:
    r = minimize(neg, s0, method='SLSQP', constraints=cons, bounds=[(1e-4, 1 / 3), (1e-3, 1), (1e-3, 0.999)],
                 options={'ftol': 1e-14, 'maxiter': 500})
    a, b, nu = r.x; tau, g, nB, lo, hi = fam(a, b, nu)
    print("SLSQP x=10 min(thAB,thBC): %.6f at a=%.5f b=%.5f nu=%.5f g=%.8f nB=%.4f nC=%.4f thAB=%.6f thBC=%.6f thAC=%.6f" % (
        -r.fun, a, b, nu, g, nB, lo, th(nB, a), abs(nu - .25), th(lo, a)))
def neg3(z):
    a, b, nu = z; tau, g, nB, lo, hi = fam(a, b, nu); return -min(th(nB, a), abs(nu - 0.25), th(lo, a))
r = minimize(neg3, (0.18, 0.29, 0.62), method='SLSQP', constraints=cons, bounds=[(1e-4, 1 / 3), (1e-3, 1), (1e-3, 0.999)],
             options={'ftol': 1e-14, 'maxiter': 500})
a, b, nu = r.x; tau, g, nB, lo, hi = fam(a, b, nu)
print("SLSQP x=10 min of three: %.6f at a=%.5f b=%.5f nu=%.5f g=%.8f nB=%.4f nC=%.4f" % (-r.fun, a, b, nu, g, nB, lo))
