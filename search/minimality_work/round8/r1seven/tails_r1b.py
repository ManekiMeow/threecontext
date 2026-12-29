"""Guidance: max over rank-one seven-plane tails of min(theta_AB, theta_AC, theta_BC).
x = 10: (i) 9a^2/(64 beta^2) = nu*(nu_C - 3a/4) (equality), x >= 11: <= ;  (ii) gamma^2 <= (1-nu)(1-nu_C-a/4),
gamma = beta + 3a/(8beta), nu_B = 3a/4 + beta^2, theta_XY^2 = (nu_X-1/4)^2 + 3a/4 (X = B, C), theta_BC = |nu-1/4|."""
import numpy as np
from scipy.optimize import minimize
def th(p, x):
    a, beta, nu, nC = p
    nB = 0.75*a + beta**2
    return np.array([np.sqrt((nB-.25)**2+.75*a), np.sqrt((nC-.25)**2+.75*a), abs(nu-.25)])
def cons(p, x):
    a, beta, nu, nC = p
    g = beta + 3*a/(8*beta)
    c1 = nu*(nC-0.75*a) - 9*a*a/(64*beta*beta)     # >= 0 (= 0 for x = 10)
    c2 = (1-nu)*(1-nC-a/4) - g*g                    # >= 0
    return c1, c2
rng = np.random.default_rng(0)
import sys
for x in (int(sys.argv[1]),):
    best = 0; bp = None
    for t in range(int(sys.argv[2])):
        p0 = np.array([rng.uniform(0.001, 1/3), rng.uniform(0.01, 1), rng.uniform(0.001, 0.999), rng.uniform(0, 1)])
        f = lambda p: -min(th(p, x))
        cs = [{'type': 'eq' if x == 10 else 'ineq', 'fun': lambda p: cons(p, x)[0]},
              {'type': 'ineq', 'fun': lambda p: cons(p, x)[1]}]
        bnds = [(1e-6, 1/3), (1e-3, 1), (1e-6, 1-1e-6), (0, 1)]
        try:
            r = minimize(f, p0, constraints=cs, bounds=bnds, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        except Exception:
            continue
        if not r.success: continue
        c1, c2 = cons(r.x, x)
        if (x == 10 and abs(c1) > 1e-9) or c1 < -1e-9 or c2 < -1e-9: continue
        if -r.fun > best: best, bp = -r.fun, r.x
    print("x=%d: max min theta = %.6f at (a, beta, nu_BC, nu_C) = %s, thetas %s" % (x, best, np.round(bp, 6), np.round(th(bp, x), 6)))
