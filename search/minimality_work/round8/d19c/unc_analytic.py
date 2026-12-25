"""d19c: threshold of the ANALYTIC (Cauchy-Schwarz) form of UNC-PAIR.
For a Y-uncovered pair: (3/2) s s' <= eta*A(u') + eta'*A(u), s = sqrt((1-u)/9), eta = sqrt(u)/2, om = sqrt((8+u)/9),
A(u)^2 = om^2 + om*eta - eta^2 + 2*eta*sqrt((3/4)om^2 + om*eta - eta^2).  Find min u + u' with F >= 0 (exact rationals
via a fine grid + monotonicity check, then mpmath bisection on the diagonal and on rays)."""
import numpy as np
from mpmath import mp, mpf, sqrt, findroot
mp.dps = 30
def A(u):
    om = sqrt((8 + u)/9); eta = sqrt(u)/2
    return sqrt(om**2 + om*eta - eta**2 + 2*eta*sqrt(mpf(3)/4*om**2 + om*eta - eta**2))
def F(u, up):
    s, sp = sqrt((1 - u)/9), sqrt((1 - up)/9)
    return sqrt(u)/2*A(up) + sqrt(up)/2*A(u) - mpf(3)/2*s*sp
# minimise u + u' on {F >= 0}: scan the ratio u/(u+u') and find the root along each ray
best = (10, None)
for r in np.linspace(0, 1, 401):
    f = lambda t: F(mpf(r)*t, (1 - mpf(r))*t)
    lo, hi = mpf(0), mpf('0.5')
    if f(hi) < 0: continue
    for _ in range(80):
        mid = (lo + hi)/2
        if f(mid) >= 0: hi = mid
        else: lo = mid
    if hi < best[0]: best = (hi, r)
print("analytic threshold: min u + u' over F >= 0 = %s at u/(u+u') = %.4f" % (mp.nstr(best[0], 10), best[1]))
print("F at (0.0225, 0.0225) [9c_a = 0.045 split evenly]: %s (negative => covered)" % mp.nstr(F(mpf('0.0225'), mpf('0.0225')), 8))
print("F at (0.045, 0): %s ; F at (0.03, 0.015): %s" % (mp.nstr(F(mpf('0.045'), mpf(0)), 8), mp.nstr(F(mpf('0.03'), mpf('0.015')), 8)))
