"""Constants of DEG1-NB (degree-one event a, N_B(a) = {b}, rho = c_a/c_b): for n = |N_A(b)| != 4 the column identity
at b forces alpha*rho + beta*sqrt(rho) > gamma; rho_n = positive root squared.  Exact sympy roots + float values;
c_star = sup of c_b allowed by Prop 3.83(b) when rho > rho_2."""
import sympy as sp
t, c = sp.symbols('t c', positive=True)
cases = {2: (1, sp.Rational(8, 9), sp.Rational(2, 3)),
         3: (sp.Rational(23, 27), 4*sp.sqrt(7)/9, sp.Rational(1, 3)),
         5: (sp.Rational(7, 9), 4*sp.sqrt(10)/9, sp.Rational(1, 3)),
         6: (sp.Rational(5, 3), sp.sqrt(2), sp.Rational(2, 3))}
rho = {}
for n, (al, be, ga) in cases.items():
    r = [s for s in sp.solve(al*t**2 + be*t - ga, t) if s.is_positive][0]
    rho[n] = sp.nsimplify(sp.expand(r**2))
    print("n = %s%s: rho_n = %s = %.6f" % (n, "+" if n == 6 else "", sp.simplify(sp.expand(r**2)), float(r**2)))
r2 = rho[2]
f = (1 - 9*c)/(1 - 3*c)**2 - r2/(1 - r2*c)
cs = sp.nsolve(f, c, 0.097)
print("n = 2: c_b < c_star = %.6f  (root of (1-9c)/(1-3c)^2 = rho_2/(1-rho_2 c)); f(0.0977) = %.3e > 0, f(0.0978) = %.3e < 0"
      % (cs, float(f.subs(c, sp.Rational(977, 10000))), float(f.subs(c, sp.Rational(978, 10000)))))
