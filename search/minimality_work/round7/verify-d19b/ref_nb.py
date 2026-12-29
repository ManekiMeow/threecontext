"""Referee check of DEG1-NB (independent code).
(1) exact roots of alpha t^2 + beta t - gamma (sympy, own derivation) and the c_b bound for n = 2;
(2) brute-force scan of the region allowed by the EXACT DEG1-COL inequality
      |c_b - c_a - m K| <= 2 s_b sqrt(m - m^2/(1-c_a)) sqrt(2 c_a (1-c_b)/(1-c_a)),  K = 3c_b - c_a(1-3c_b)/(1-c_a),
    with 0 < c_a < c_b <= 1/9, c_a <= 1/25, m in [k(1/9 - c_a), min(k/9, 1 - c_a)], k = n - 1:
    min feasible rho = c_a/c_b per n (must exceed rho_n), and for n = 2 the max feasible c_b under Prop 3.83(b)."""
import numpy as np
import sympy as sp

t = sp.symbols('t', positive=True)
cases = {2: (sp.Integer(1), sp.Rational(8, 9), sp.Rational(2, 3)),
         3: (sp.Rational(23, 27), 4 * sp.sqrt(7) / 9, sp.Rational(1, 3)),
         5: (sp.Rational(7, 9), 4 * sp.sqrt(10) / 9, sp.Rational(1, 3)),
         6: (sp.Rational(5, 3), sp.sqrt(2), sp.Rational(2, 3))}
claimed = {2: (86 - 8 * sp.sqrt(70)) / 81, 3: (711 - 36 * sp.sqrt(357)) / 529, 5: (101 - 4 * sp.sqrt(610)) / 49,
           6: (19 - 3 * sp.sqrt(29)) / 25}
rho_n = {}
for n, (al, be, ga) in cases.items():
    root = (-be + sp.sqrt(be ** 2 + 4 * al * ga)) / (2 * al)
    r2 = sp.simplify(sp.expand(root ** 2))
    diff = sp.simplify(r2 - claimed[n])
    rho_n[n] = float(r2)
    print("n = %d: rho_n = %s = %.8f ; claimed closed form matches: %s" % (n, r2, float(r2), diff == 0))
# c_b bound for n = 2, exact rational evaluation
c = sp.symbols('c')
r2 = claimed[2]
f = (1 - 9 * c) / (1 - 3 * c) ** 2 - r2 / (1 - r2 * c)
for cv in (sp.Rational(9773, 100000), sp.Rational(9774, 100000), sp.Rational(978, 10000)):
    print("  f(%s) = %s" % (cv, sp.N(f.subs(c, cv), 15)))
print("  root of f near 0.0977:", sp.nsolve(f, c, 0.0977))
print("  derivative of (1-9c)/(1-3c)^2:", sp.simplify(sp.diff((1 - 9 * c) / (1 - 3 * c) ** 2, c)))

# (2) scan
def scan(n, ncb=500, nrho=700, nm=300, impose83=False):
    k = n - 1
    cbs = np.linspace(1e-4, 1 / 9, ncb)
    rhos = np.concatenate([np.geomspace(1e-4, 0.3, nrho // 2), np.linspace(0.3, 0.9999, nrho - nrho // 2)])
    best_rho = np.inf; best_pt = None; max_cb = -np.inf
    lam = np.linspace(0, 1, nm)
    for cb in cbs:
        ca = rhos * cb                                   # (nrho,)
        ok = ca <= 1 / 25
        if impose83:
            ok &= ca / (1 - ca) <= cb * (1 - 9 * cb) / (1 - 3 * cb) ** 2
        lo = k * (1 / 9 - ca); hi = np.minimum(k / 9, 1 - ca)
        ok &= lo <= hi
        m = lo[:, None] + (hi - lo)[:, None] * lam[None, :]   # (nrho, nm)
        K = 3 * cb - ca * (1 - 3 * cb) / (1 - ca)
        L = cb - ca[:, None] - m * K[:, None]
        q = np.maximum(m - m ** 2 / (1 - ca[:, None]), 0)
        Rr = 2 * np.sqrt(cb) * np.sqrt(q) * np.sqrt(2 * ca * (1 - cb) / (1 - ca))[:, None]
        feas = (np.abs(L) <= Rr).any(axis=1) & ok
        if feas.any():
            i = np.argmax(feas)       # smallest rho index (rhos increasing)
            if rhos[i] < best_rho:
                best_rho = rhos[i]; best_pt = (cb, rhos[i])
            max_cb = max(max_cb, cb)
    return best_rho, best_pt, max_cb

print("scan (exact DEG1-COL inequality; grid c_b x rho x m = 500 x 700 x 300):")
for n in range(2, 11):
    br, pt, mcb = scan(n)
    thr = rho_n.get(n, rho_n[6] if n >= 6 else None)
    print("  n = %2d: min feasible rho = %s  (proof threshold %s) at (c_b, rho) = %s" % (
        n, "none" if br == np.inf else "%.5f" % br, "-" if thr is None else "%.5f" % thr, pt))
br, pt, mcb = scan(2, impose83=True)
print("  n = 2 with Prop 3.83(b): max feasible c_b = %.5f (claimed bound c_b < 0.0978); min rho %.5f" % (mcb, br))
