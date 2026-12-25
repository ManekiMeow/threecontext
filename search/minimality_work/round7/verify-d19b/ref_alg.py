"""Symbolic re-check (sympy) of the scalar algebra in KF19, DEG1-LINE, DEG1-COL, DEG1-NB."""
import sympy as sp
ca, cb, cx, m, X = sp.symbols('c_a c_b c_x m X', positive=True)
sa, sb = sp.sqrt(ca), sp.sqrt(cb)
# KF19 (ii): 9c/4 - c(1-9c)/(4(1-c)) = 2c/(1-c)
print("KF19 2c/(1-c):", sp.simplify(9*cx/4 - cx*(1 - 9*cx)/(4*(1 - cx)) - 2*cx/(1 - cx)) == 0)
# DEG1-LINE(b): 9/4 - (1-9c_a)/(4(1-c_a)) = 2/(1-c_a)
print("LINE(b) coefficient:", sp.simplify(sp.Rational(9, 4) - (1 - 9*ca)/(4*(1 - ca)) - 2/(1 - ca)) == 0)
# DEG1-LINE(c): 16 c_a m/((1-c_a)^2 u_a) <= 2c_a/(1-c_a)  <=>  m <= (1-c_a) u_a/8
ua = 1 - 9*ca
print("LINE(c) bound:", sp.simplify(2*ca/(1 - ca) * (1 - ca)**2 * ua/(16*ca) - (1 - ca)*ua/8) == 0)
# DEG1-LINE(d): 8(2/9 - 2c) - (1-c)(1-9c) = 7/9 - 6c - 9c^2, positive on [0, 1/25]
p = sp.expand(8*(sp.Rational(2, 9) - 2*ca) - (1 - ca)*(1 - 9*ca))
print("LINE(d) polynomial:", p, "; at 1/25:", p.subs(ca, sp.Rational(1, 25)), "; roots:", sp.solve(p, ca))
# DEG1-LINE(e): u <= 4/163 => u/8 <= 1/326
print("LINE(e):", sp.Rational(4, 163)/8 == sp.Rational(1, 326))
# DEG1-COL: insert <g_b|E g_a> = (s_a/(2 s_b))(1-3c_b) in the general identity
# s_b(1 - 3c_a - 3m) = 2 s_a (1 - m/(1-c_a)) <g_b|E g_a> + 2 X  (X = <g_b|E P_U' psi_M>), multiply by s_b
K = 3*cb - ca*(1 - 3*cb)/(1 - ca)
lhs = cb*(1 - 3*ca - 3*m) - 2*sb*sa*(1 - m/(1 - ca))*(sa/(2*sb))*(1 - 3*cb)
print("COL identity:", sp.simplify(lhs - (cb - ca - m*K)) == 0)
# |P_U' psi_M|^2 = m - m^2 - c_a m^2/(1-c_a) = m - m^2/(1-c_a)
print("COL norm:", sp.simplify(m - m**2 - ca*m**2/(1 - ca) - (m - m**2/(1 - ca))) == 0)
# K > 0 criterion: c_b(1-c_a) - c_a(1-3c_b) = c_b - c_a + 2 c_a c_b
print("K>0 criterion:", sp.expand(cb*(1 - ca) - ca*(1 - 3*cb)))
# DEG1-NB constants: m(1-m) values and R coefficients
for k, mm in [(1, sp.Rational(1, 9)), (2, sp.Rational(2, 9)), (4, sp.Rational(4, 9))]:
    print("k=%d: m(1-m) = %s, 2 sqrt2 sqrt(m(1-m)) = %s" % (k, mm*(1 - mm), sp.nsimplify(2*sp.sqrt(2)*sp.sqrt(mm*(1 - mm)))))
print("k>=5: 2 sqrt2 * 1/2 =", sp.sqrt(2))
# k = 2 lower bound: c_b - c_a - (2/9)(3c_b - (2/3)c_a)
print("k=2 L-bound:", sp.expand(cb - ca - sp.Rational(2, 9)*(3*cb - sp.Rational(2, 3)*ca)))
# k = 4: (4/3)c_b - (4/3)c_a - (4/9)c_a - c_b + c_a
print("k=4 -L-bound:", sp.expand(sp.Rational(4, 3)*cb - sp.Rational(4, 3)*ca - sp.Rational(4, 9)*ca - cb + ca))
