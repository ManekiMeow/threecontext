"""(1) exact rational check of a feasible x = 10 point with min(thAB, thBC) > 0.3709; (2) SLSQP for max thAB given nu >= numin;
(3) an explicit x = 11 tail GEOMETRY (vectors l_perp, b', 2-dim C_1 in R^5) with theta sum close to 7/4."""
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
# (1)
a, b, nu = Fr(18176, 100000), Fr(2798, 10000), Fr(62091, 100000)
for (a, b, nu) in [(Fr(18176, 100000), Fr(2798, 10000), Fr(62090, 100000)), (Fr(18176, 100000), Fr(2797, 10000), Fr(62089, 100000))]:
    tau = 3 * a / (8 * b); g = a + tau ** 2 / nu + (b + tau) ** 2 / (1 - nu)
    nB = Fr(3, 4) * a + b * b; thAB2 = (nB - Fr(1, 4)) ** 2 + Fr(3, 4) * a; thBC = nu - Fr(1, 4)
    print("x=10 point a=%s b=%s nu=%s: g<=1? %s (g-1=%.2e)  thAB=%.6f thBC=%.6f" % (a, b, nu, g <= 1, float(g - 1), float(thAB2) ** .5, float(thBC)))
# (2)
def fam(a, b, nu):
    tau = 3 * a / (8 * b); return a + tau ** 2 / nu + (b + tau) ** 2 / (1 - nu), 0.75 * a + b * b
for numin in (7 / 12, 0.658, (3 + 2 * 6 ** .5) / 12, 0.777, (3 + 2 * 10 ** .5) / 12):
    best = 0
    for s0 in [(0.19, 0.28, numin + 1e-3), (0.17, 0.26, numin + 0.01), (0.12, 0.2, numin + 1e-3), (0.25, 0.35, numin + 1e-3)]:
        r = minimize(lambda z: -((fam(*z)[1] - 0.25) ** 2 + 0.75 * z[0]), s0, method='SLSQP',
                     constraints=[{'type': 'ineq', 'fun': lambda z: 1 - fam(*z)[0]}],
                     bounds=[(1e-5, 1 / 3), (1e-3, 1), (numin, 0.9999)], options={'ftol': 1e-15, 'maxiter': 1000})
        if fam(*r.x)[0] <= 1 + 1e-9: best = max(best, (-r.fun) ** .5)
    print("max thAB given nu >= %.5f : %.5f" % (numin, best))
# (3) geometry: R' = R^5 with ONB e1..e5; b' = e1; C_1 = span(f1 = cos t e1 + sin t e3, f2 = e2);
# l_perp = L * unit(x1 e1 + e2 + x3 e3 + x4 e4); alpha from the triple constraint <l|b'><b'|P_C1|l> = -(3/8) alpha^2
def geo(t, x1, x3, x4):
    e = np.eye(5); bp = e[0]; f1 = np.cos(t) * e[0] + np.sin(t) * e[2]; f2 = e[1]
    PC1 = np.outer(f1, f1) + np.outer(f2, f2); u = x1 * e[0] + e[1] + x3 * e[2] + x4 * e[3]; u /= np.linalg.norm(u)
    T = (u @ bp) * (bp @ PC1 @ u)            # = <u|b'><b'|P_C1|u>, need T < 0
    assert T < 0
    L2 = (3 / 8) / (3 / 8 - T); a = 1 - L2; lp = np.sqrt(L2) * u
    beta = lp @ bp; tau = -(bp @ PC1 @ lp); nu = bp @ PC1 @ bp; nB = 0.75 * a + beta ** 2; nC = 0.75 * a + lp @ PC1 @ lp
    assert abs(tau - 3 * a / (8 * beta)) < 1e-12
    th = lambda n: np.sqrt((n - 0.25) ** 2 + 0.75 * a)
    return a, beta, nu, nB, nC, th(nB) + th(nC) + abs(nu - 0.25)
for (t, x1, x3) in [(0.2, 0.002, -0.05), (0.1, 0.0005, -0.02), (0.05, 1e-4, -0.006)]:
    a, beta, nu, nB, nC, S = geo(t, x1, x3, 0.0)
    print("x=11 geometry: a=%.2e beta=%.2e nu_BC=%.4f nu_B=%.4f nu_C=%.4f  nu_B+nu_C=%.4f  theta sum = %.4f" % (a, beta, nu, nB, nC, nB + nC, S))
