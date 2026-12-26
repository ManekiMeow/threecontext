"""Referee: exact checks of the constants and elementary inequalities of D19E-NB7, D19E-NBTHR, D19E-C0, D19E-XB."""
import sympy as sp
import mpmath as mp
from fractions import Fraction as F
mp.mp.dps = 40
c, s, R, cb, mu = sp.symbols('c s R c_b mu', real=True)

def no_root_in(poly, lo, hi):
    """True iff poly has no real root in [lo, hi] (exact, via sympy real_roots / Sturm)."""
    P = sp.Poly(sp.expand(poly), c)
    return all(not (lo <= r <= hi) for r in P.real_roots())

print("=== NB7, k = 6 elementary chain on c = c_b in (0, 1/9]")
lo, hi = sp.Integer(0), sp.Rational(1, 9)
# (i) sqrt(4-10c+6c^2) >= 2 - 5c/2 - c^2/8: square difference = c^2 (1/4 - 5c/8 - c^2/64)
d1 = sp.expand((4 - 10*c + 6*c**2) - (2 - sp.Rational(5, 2)*c - c**2/8)**2)
print(" (4-10c+6c^2) - (2-5c/2-c^2/8)^2 =", sp.factor(d1))
print("   1/4 - 5c/8 - c^2/64 > 0 on [0,1/9]:", no_root_in(sp.Rational(1, 4) - sp.Rational(5, 8)*c - c**2/64, lo, hi),
      " value at 0:", sp.Rational(1, 4), "; 2 - 5c/2 - c^2/8 at 1/9:", (2 - sp.Rational(5, 2)*c - c**2/8).subs(c, hi))
# (ii) sqrt(1-4c+6c^2) <= (1-c)^2 + 3c^3: difference of squares
d2 = sp.expand(((1 - c)**2 + 3*c**3)**2 - (1 - 4*c + 6*c**2))
print(" ((1-c)^2+3c^3)^2 - (1-4c+6c^2) =", sp.factor(d2))
print("   2 - 11c + 6c^2 + 9c^3 > 0 on [0,1/9]:", no_root_in(2 - 11*c + 6*c**2 + 9*c**3, lo, hi),
      " min over [0,1/9] attained at endpoint 1/9:", (2 - 11*c + 6*c**2 + 9*c**3).subs(c, hi), "=",
      float((2 - 11*c + 6*c**2 + 9*c**3).subs(c, hi)))
# also the false bound sqrt(1-4c+6c^2) <= (1-c)^2 (attack's first version)
d2f = sp.expand((1 - c)**4 - (1 - 4*c + 6*c**2))
print(" (1-c)^4 - (1-4c+6c^2) =", sp.factor(d2f), "(negative for small c > 0: first version false, as recorded)")
# (iii) 1 - c/2 - 9c^2/8 - 3c^3 > 1 - 3c/2  <=>  c(1 - 9c/8 - 3c^2) > 0
print(" (1 - c/2 - 9c^2/8 - 3c^3) - (1 - 3c/2) =", sp.factor(1 - c/2 - sp.Rational(9, 8)*c**2 - 3*c**3 - (1 - sp.Rational(3, 2)*c)),
      "; 1 - 9c/8 - 3c^2 > 0 on [0,1/9]:", no_root_in(1 - sp.Rational(9, 8)*c - 3*c**2, lo, hi))
# (iv) 1 - 3c/2 >= sqrt(1-3c): (1-3c/2)^2 - (1-3c) = 9c^2/4
print(" (1-3c/2)^2 - (1-3c) =", sp.expand((1 - sp.Rational(3, 2)*c)**2 - (1 - 3*c)))
# (v) q <= (1-9c)/(1-3c)^2 <= 1-3c
print(" (1-3c)^3 - (1-9c) =", sp.factor(sp.expand((1 - 3*c)**3 - (1 - 9*c))))
# direct check of L(4-6c) > sqrt(1-3c) on a fine grid (mpmath) as a sanity check
Lfun = lambda cc, RR: mp.sqrt((1 - cc)*RR) - mp.sqrt(1 - cc*RR)
mn = min(Lfun(cc, 4 - 6*cc) - mp.sqrt(1 - 3*cc) for cc in [mp.mpf(i)/90000 for i in range(1, 10001)])
print(" grid min of L(4-6c) - sqrt(1-3c) over (0,1/9]:", mp.nstr(mn, 8))
# k >= 7
print(" k>=7: (7/9-c)/(1-c) at c=1/9 =", (sp.Rational(7, 9) - hi)/(1 - hi), "; sqrt(6*8/9)-1 =", mp.nstr(mp.sqrt(mp.mpf(48)/9) - 1, 10))
# derivative checks for L, L'
L = sp.sqrt((1 - cb)*R) - sp.sqrt(1 - cb*R); Lp = -L
print(" dL/dR =", sp.simplify(sp.diff(L, R)), " ; dL/dc_b =", sp.simplify(sp.diff(L, cb)))

print("=== NBTHR closed forms")
s6 = (sp.sqrt(13) - 2)/3; s5 = (sp.sqrt(46) - 5)/7
print(" n=6: root of 3s^2+4s-3:", sp.nsimplify(s6), " check:", sp.simplify(3*s6**2 + 4*s6 - 3), " q =", sp.N(s6**2, 12))
print(" n=5: root of 7s^2+10s-3:", sp.nsimplify(s5), " check:", sp.simplify(7*s5**2 + 10*s5 - 3), " q =", sp.N(s5**2, 12))
# derivation of the quadratics
print(" n=6: (1+s)^2 - (5/2 - s^2/2) =", sp.expand((1 + s)**2 - (sp.Rational(5, 2) - s**2/2)), "(= (3s^2+4s-3)/2)")
print(" n=5: (1+s)^2 - (8/5 - 2s^2/5) =", sp.expand((1 + s)**2 - (sp.Rational(8, 5) - 2*s**2/5)), "(= (7s^2+10s-3)/5)")
r2 = mp.findroot(lambda t: t - 1 + mp.sqrt(2/(8 - t**2)), 0.49)
r3 = mp.findroot(lambda t: t - 1 + mp.sqrt(4/(7 - t**2)), 0.24)
print(" n=2: s =", mp.nstr(r2, 15), " q =", mp.nstr(r2**2, 15))
print(" n=3: s =", mp.nstr(r3, 15), " q =", mp.nstr(r3**2, 15), "(3.116(f): (711-36sqrt357)/529 =", mp.nstr((711 - 36*mp.sqrt(357))/529, 10), ")")
# R-bounds
ca = sp.symbols('c_a', positive=True)
for k in [1, 2, 4, 5, 6]:
    mlo = sp.Rational(k, 9) - ca; mhi = sp.Rational(k, 9)
    Rlo = sp.simplify(2*(mlo/(1 - ca))/(1 - mlo/(1 - ca))); Rhi = sp.simplify(2*(mhi/(1 - ca))/(1 - mhi/(1 - ca)))
    print("  k=%d: R >= %s ; R <= %s" % (k, sp.simplify(Rlo), sp.simplify(Rhi)))

print("=== C0 constants K(c_a) = 2/min(phi(mu2), phi(mu4)) (exact rationals)")
phi = lambda m: (1 - 3*m)**2/(4*m*(1 - m))
for cc in [F(1, 25), F(1, 50), F(1, 100), F(1, 200), F(1, 326), F(0)]:
    m2 = F(2, 9)/(1 - cc); m4 = (F(4, 9) - cc)/(1 - cc)
    K = 2/min(phi(m2), phi(m4))
    print("  c_a = %-6s mu2 = %-10s mu4 = %-10s K = %s = %.5f" % (cc, m2, m4, K, float(K)))
# monotonicity of K: sample
import numpy as np
cs = np.linspace(0, 1/25, 2001)
Ks = [2/min(phi(F(2, 9)/(1 - F(x))), phi((F(4, 9) - F(x))/(1 - F(x)))) for x in cs]
print("  K increasing on a 2001-point grid of [0,1/25]:", all(float(Ks[i]) <= float(Ks[i + 1]) for i in range(len(Ks) - 1)))
print("  d ln phi/d mu =", sp.simplify(sp.diff(sp.log((1 - 3*mu)**2/(4*mu*(1 - mu))), mu)))

print("=== XB constants K'(c_a) = (9/4)/min(1/8, (1/3-3c_a)^2/(16/9-4c_a))")
f = lambda m: (1 - 3*m)**2/(4*m)
print("  f(2/9) =", f(F(2, 9)), "; f(4/9 - c) == (1/3-3c)^2/(16/9-4c):",
      sp.simplify(((1 - 3*(sp.Rational(4, 9) - c))**2/(4*(sp.Rational(4, 9) - c))) - (sp.Rational(1, 3) - 3*c)**2/(sp.Rational(16, 9) - 4*c)) == 0)
print("  f'(m) =", sp.factor(sp.diff((1 - 3*mu)**2/(4*mu), mu)))
for cc in [F(1, 25), F(1, 200), F(1, 326), F(0)]:
    g = (F(1, 3) - 3*cc)**2/(F(16, 9) - 4*cc)
    Kp = F(9, 4)/min(F(1, 8), g)
    print("  c_a = %-6s  (1/3-3c)^2/(16/9-4c) = %.6f  K' = %s = %.4f" % (cc, float(g), Kp, float(Kp)))
