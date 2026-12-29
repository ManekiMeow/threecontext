"""Referee (round 9, h8k): exact symbolic checks of the algebra in COLB-EX, K2-CLOSE-EX, K2-OPEN-REGION, COLB-EX+,
CROSS, K1-DREQ, K1-TWIN, K1-EXTREME.  Independent of the attack scripts (sympy, exact)."""
import sympy as sp

ok = []
def chk(name, expr):
    e = sp.simplify(sp.expand(expr))
    ok.append((name, e == 0))
    print(("OK  " if e == 0 else "FAIL") + "  " + name + ("" if e == 0 else "   residual: " + str(e)))

nu, chi, l = sp.symbols('nu chi l', positive=True)
a1, a2, b1, b2 = sp.symbols('a1 a2 b1 b2', real=True)
a = a1 + sp.I * a2; b = b1 + sp.I * b2
sn = sp.sqrt(nu)
# COLB-EX: beta = chi Re(conj(phi) b), phi = sqrt(nu) a + chi b ; beta = t^*Bt ; u = t^*Gt
phi = sn * a + chi * b
beta = chi * sp.re(sp.expand(sp.conjugate(phi) * b))
t = sp.Matrix([a, b]); td = t.H
B = sp.Matrix([[0, chi * sn / 2], [chi * sn / 2, chi ** 2]])
G = sp.Matrix([[1, 2 * sn * chi], [2 * sn * chi, 1]])
chk("COLB-EX: beta = t^*Bt", beta - sp.re(sp.expand((td * B * t)[0])))
u = sp.re(sp.expand((td * G * t)[0]))
chk("COLB-EX: u = |a|^2+|b|^2+4 sqrt(nu) chi Re(conj a b)", u - (a1**2 + a2**2 + b1**2 + b2**2 + 4 * sn * chi * (a1 * b1 + a2 * b2)))
q = (B - l * G).det()
qcl = (1 - 4 * nu * chi**2) * l**2 - chi**2 * (1 - 2 * nu) * l - nu * chi**2 / 4
chk("COLB-EX: det(B - lG) = q(l)", q - qcl)
chk("COLB-EX: q(1/6) = (1 - chi^2(6+nu))/36", qcl.subs(l, sp.Rational(1, 6)) - (1 - chi**2 * (6 + nu)) / 36)
chk("COLB-EX: q(0) = -nu chi^2/4", qcl.subs(l, 0) + nu * chi**2 / 4)
D = chi**4 * (1 - 2 * nu)**2 + nu * chi**2 * (1 - 4 * nu * chi**2)
for sgn in (1, -1):
    r = (chi**2 * (1 - 2 * nu) + sgn * sp.sqrt(D)) / (2 * (1 - 4 * nu * chi**2))
    chk("COLB-EX: closed-form root (%+d) solves q" % sgn, sp.expand(qcl.subs(l, r) * (1 - 4 * nu * chi**2)))
# chi threshold
x = sp.symbols('x', positive=True)
chk("K2-CLOSE-EX: ((3-sqrt5)/2)^2 = (7-3sqrt5)/2", ((3 - sp.sqrt(5)) / 2)**2 - (7 - 3 * sp.sqrt(5)) / 2)
chk("K2-CLOSE-EX: chi^2 = (7-3sqrt5)/2 is a root of chi^4 - 7chi^2 + 1", ((7 - 3 * sp.sqrt(5)) / 2)**2 - 7 * (7 - 3 * sp.sqrt(5)) / 2 + 1)
print("   chi_* =", sp.N((3 - sp.sqrt(5)) / 2, 12))
# K2-OPEN-REGION: nu(1-nu) = 1/28 roots
r1 = (1 - sp.sqrt(sp.Rational(6, 7))) / 2
chk("K2-OPEN-REGION: (1-sqrt(6/7))/2 solves nu(1-nu) = 1/28", r1 * (1 - r1) - sp.Rational(1, 28))
print("   interval: (%s, %s)" % (sp.N(r1, 8), sp.N(1 - r1, 8)))
nY, nZ = sp.symbols('nY nZ', positive=True)
chk("K2-OPEN-REGION: (1-nY)(1-nZ) - nY nZ = 1 - nY - nZ", (1 - nY) * (1 - nZ) - nY * nZ - (1 - nY - nZ))
# COLB-EX+
c, n, U, dl, th, rho = sp.symbols('c n U delta theta rho', positive=True)
chk("COLB-EX+: c d + c d^2/(9-n+U) = 6 c d/(9-n+U) at d = n-3-U",
    (c * dl + c * dl**2 / (9 - n + U) - 6 * c * dl / (9 - n + U)).subs(dl, n - 3 - U))
for nn, uu in [(5, sp.Rational(4, 9)), (6, sp.Rational(2, 3)), (7, sp.Rational(4, 5)), (8, sp.Rational(8, 9)), (9, sp.Rational(20, 21))]:
    rr = sp.Rational(36 * (nn - 4), 10 - nn)
    chk("COLB-EX+(iii): n=%d: rho = %s, u = rho/(9+rho) = %s" % (nn, rr, uu), rr / (9 + rr) - uu)
# d/dU of (n-3-U)/(9-n+U) = -6/(9-n+U)^2 < 0
chk("COLB-EX+(i): d/dU (n-3-U)/(9-n+U) = -6/(9-n+U)^2", sp.diff((n - 3 - U) / (9 - n + U), U) + 6 / (9 - n + U)**2)
# CROSS: P = 3 s R + U phi with R = k phi (k real; COL-CS: s R conj(phi) real = -c delta/3), c = s^2
s, k, p1, p2 = sp.symbols('s k p1 p2', real=True)
ph = p1 + sp.I * p2
R = k * ph
P = 3 * s * R + U * ph
cross = 4 * sp.re(sp.expand(sp.conjugate(P) * (ph - P)))
delta_expr = -3 * s * k * (p1**2 + p2**2) / s**2  # from s R conj(phi) = s k |phi|^2 = -c delta/3, c = s^2
Phi2 = p1**2 + p2**2
f = 4 * U * (1 - U) * Phi2 - 4 * s**2 * delta_expr * (1 - 2 * U) - 36 * s**2 * k**2 * Phi2
chk("CROSS: 4Re(conj(P)(phi-P)) = 4U(1-U)Phi^2 - 4c delta(1-2U) - 36c|R|^2", cross - f)
# K1-DREQ
p = sp.symbols('p', real=True)
chk("K1-DREQ d=1: 3(3/4-p)^2 - (45/4)p(1-3p) = (147/4)(p-3/14)^2",
    3 * (sp.Rational(3, 4) - p)**2 - sp.Rational(45, 4) * p * (1 - 3 * p) - sp.Rational(147, 4) * (p - sp.Rational(3, 14))**2)
chk("K1-DREQ d=2: (3/4-p)^2 - (9/16)p(2/3-p) = (25/16)(p-3/5)^2",
    (sp.Rational(3, 4) - p)**2 - sp.Rational(9, 16) * p * (sp.Rational(2, 3) - p) - sp.Rational(25, 16) * (p - sp.Rational(3, 5))**2)
chk("K1-DREQ: rho = 45/4 -> u = 5/9", sp.Rational(45, 4) / (9 + sp.Rational(45, 4)) - sp.Rational(5, 9))
chk("K1-DREQ: rho = 9/16 -> u = 1/17", sp.Rational(9, 16) / (9 + sp.Rational(9, 16)) - sp.Rational(1, 17))
# d=1 extremal: c = 1/14, |phi|^2 = u: rho = (3/4-3c)^2/(c(1-9c))
cc = sp.Rational(1, 14)
chk("K1-DREQ d=1 extremal value at c = 1/14", (sp.Rational(3, 4) - 3 * cc)**2 / (cc * (1 - 9 * cc)) - sp.Rational(45, 4))
cc = sp.Rational(1, 10); m = 2 * cc
chk("K1-DREQ d=2 extremal value at c1 = c2 = 1/10", (sp.Rational(3, 4) - 3 * m)**2 / (2 * cc * (1 - 9 * cc) * 2) - sp.Rational(9, 16))
# K1-TWIN: kappa = 1/(4c) - 3, rho >= kappa^2 c/(1-9c) = (1-12c)^2/(16 c (1-9c))
kap = 1 / (4 * c) - 3
chk("K1-TWIN: kappa^2 c/(1-9c) = (1-12c)^2/(16c(1-9c))", kap**2 * c / (1 - 9 * c) - (1 - 12 * c)**2 / (16 * c * (1 - 9 * c)))
# K1-EXTREME
g, m = sp.symbols('g m', positive=True)
sx = sp.sqrt(c)
chk("K1-EXTREME: (C) first component s + 3 m s/(4c) = 3 s at m = 8c/3", (sx + 3 * m * sx / (4 * c) - 3 * sx).subs(m, 8 * c / 3))
rhop = 3 * g / (8 * c) - 9
chk("K1-EXTREME: g/(9+rho') = 8c/3", g / (9 + rhop) - 8 * c / 3)
# cross_x with sqrt(nu)a = (2/3) s r, phi = s kappa r/rho', rho' = |r|^2 (take r real > 0 WLOG for the scalar: phases cancel)
rr = sp.sqrt(rhop)
Pn = sp.Rational(2, 3) * sx * rr; phx = sx * kap * rr / rhop
crossx = 4 * Pn * (phx - Pn)
chk("K1-EXTREME: cross_x = (2/3)(1 - g + 12c)", crossx - sp.Rational(2, 3) * (1 - g + 12 * c))
print("   sum over X_1 with sum c = 1/3, sum g = 9:", sp.Rational(2, 3) * (4 - 9 + 12 * sp.Rational(1, 3)))
# complex phase version of the K1-EXTREME cross: r = |r| e^{i t}
tt = sp.symbols('tt', real=True)
rp = sp.symbols('rp', positive=True)  # rho' > 0 as a positive symbol, substituted at the end
rc = sp.sqrt(rp) * sp.exp(sp.I * tt)
Pc = sp.Rational(2, 3) * sx * rc; phc = sx * kap * rc / rp
crc = sp.simplify(4 * sp.re(sp.expand(sp.conjugate(Pc) * (phc - Pc))))
chk("K1-EXTREME: cross_x phase independent", (crc).subs(rp, rhop) - sp.Rational(2, 3) * (1 - g + 12 * c))
print("ALL OK" if all(o for _, o in ok) else "SOME FAILED")
