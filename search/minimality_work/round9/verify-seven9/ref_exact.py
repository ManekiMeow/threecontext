"""Referee check for seven9: exact rational / symbolic verification of the scalar steps of S9-TYPES, S9-DEG3,
S9-LIGHT, S9-SCORE, S9-B4, S9-HUB (own code, sympy + fractions)."""
import sympy as sp
from fractions import Fraction as F
u, U, eps, n, v = sp.symbols('u U eps n v', real=True)
p = 1 - u
# S9-ROW algebra: t = p(n - 3 - U) = 9 eps - 9u/4 ; solve for n
nsol = sp.solve(sp.Eq(p * (n - 3 - U), 9 * eps - sp.Rational(9, 4) * u), n)[0]
print('n from row identity:', sp.simplify(nsol))
# eps = 0 gives the upper bound on U (lower bound on n - 3 - U), eps = uU gives U >= gamma
gam = sp.simplify(sp.solve(sp.Eq(p * (n - 3 - U), 9 * u * U - sp.Rational(9, 4) * u), U)[0])
print('gamma(n,u) =', sp.factor(gam), ' check vs claim:', sp.simplify(gam - ((1 - u) * (n - 3) + sp.Rational(9, 4) * u) / (1 + 8 * u)))
# degree thresholds: gamma(n,u) <= 1
for nn in (5, 6, 9, 10):
    thr = sp.solve(sp.Eq(gam.subs(n, nn), 1), u)
    print('  n =', nn, ': gamma = 1 at u =', thr, ' claimed', {5: '4/31', 6: '8/35', 9: '20/47', 10: '8/17'}[nn])
# n <= 2: 9u/(4p) >= 3 - n
for nn in (2, 1):
    thr = sp.solve(sp.Eq(sp.Rational(9, 4) * u / p, 3 - nn), u)
    print('  n =', nn, ': u >=', thr, ' claimed', {2: '4/13', 1: '8/17'}[nn])
g = (4 + 5 * u) / (4 + 32 * u)
print('gamma(4,u) - g(u) =', sp.simplify(gam.subs(n, 4) - g), '; gamma(3,u) =', sp.simplify(gam.subs(n, 3)))
print('g - (5/32 + 27/(8(4+32u))) =', sp.simplify(g - (sp.Rational(5, 32) + sp.Rational(27, 8) / (4 + 32 * u))))
print("g'' =", sp.factor(sp.diff(g, u, 2)), " (positive for u > -1/8) ; g' =", sp.factor(sp.diff(g, u)))
# last claim of TYPES: u_y <= 9u_x/(4(1-u_x)) <=> u_x >= 4u_y/(9+4u_y)
uy = sp.symbols('u_y', positive=True)
print('TYPES last:', sp.solve(sp.Eq(uy, sp.Rational(9, 4) * u / (1 - u)), u))
# S9-DEG3: phi(u) = 3 g(3u/(4(1-u))) - 1 - 2u
vv = 3 * u / (4 * (1 - u))
phi = sp.simplify(3 * g.subs(u, vv) - 1 - 2 * u)
print('DEG3 phi(u) =', sp.factor(phi))
print('  phi(1/5) =', phi.subs(u, sp.Rational(1, 5)), ' (claimed 13/160)')
roots = sp.solve(sp.Eq(sp.numer(sp.together(phi)), 0), u)
print('  roots of numerator:', [sp.N(r, 12) for r in roots])
dphi = sp.simplify(sp.diff(phi, u))
print("  phi' numerator:", sp.factor(sp.numer(sp.together(dphi))), ' denominator:', sp.factor(sp.denom(sp.together(dphi))))
# S9-LIGHT
eta = sp.Rational(9, 4) * u / (1 - u)
print('LIGHT: eta(16/295) =', eta.subs(u, sp.Rational(16, 295)), '; g(4/31) =', g.subs(u, sp.Rational(4, 31)),
      '; 4/31 > 16/295:', sp.Rational(4, 31) > sp.Rational(16, 295), '; 4/13 > 16/295:', sp.Rational(4, 13) > sp.Rational(16, 295))
# S9-B4 constants
print('B4: 16/5 < 53/16:', F(16, 5) < F(53, 16), '; 5 - 27/16 =', F(5) - F(27, 16))
# S9-SCORE(b): 29/2 - 18/4 = 10 ; 10 - 18*3/16
print('SCORE(b): 29/2 - 18*(1/4) =', F(29, 2) - 18 * F(1, 4), '; 10 - 18*3/16 =', F(10) - 18 * F(3, 16))
# S9-HUB constants
kap = lambda x: 1 - ((4 + 5 * x) / (4 + 32 * x))
d = F(1, 64)
print('HUB: kappa(1/64) =', kap(d), ' < 1/10:', kap(d) < F(1, 10))
dc = F(36, 11) * d
print('HUB: (36/11)/64 =', dc, ' < 16/295:', dc < F(16, 295), '; g(9/176) =', (4 + 5 * dc) / (4 + 32 * dc), '> 1/64')
# step 2: 5 dC - 9/4 dC <= 9 dB  => dC <= 36/11 dB
print('HUB: 5 - 9/4 =', F(5) - F(9, 4), '; 9/(11/4) =', F(9) / (F(11, 4)))
# final: adding the two budgets
dB, dC = sp.symbols('dB dC', positive=True)
lhs = 5 * dC + 6 * dB * (1 - dC) + 5 * dB + 6 * dC * (1 - dB)
rhs = 9 * dB - sp.Rational(9, 2) * dB ** 2 + 9 * dC - sp.Rational(9, 2) * dC ** 2
print('HUB: rhs - lhs =', sp.expand(rhs - lhs), '  = -(2(dB+dC) - 12 dB dC + 9/2 (dB^2+dC^2))')
print('       and 12dBdC - 9/2(dB^2+dC^2) <= 3dBdC:', sp.factor(sp.expand(3 * dB * dC - (12 * dB * dC - sp.Rational(9, 2) * (dB ** 2 + dC ** 2)))))
