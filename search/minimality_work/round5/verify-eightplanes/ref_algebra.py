"""Referee: symbolic check of the kappa-substitutions (EP-TAIL -> EP-COLROW, EP-DEGPHI, EP-LOC, R4-RK1-E8) and exact
values of psi(n) in EP-DEGPHI.  Run: python3 ref_algebra.py"""
import sympy as sp
nu = sp.symbols('nu', positive=True)
k, A, B, U, n, c, th = sp.symbols('kappa A B U n c theta', real=True)
e = sp.exp(sp.I * th)
r = sp.sqrt(nu)
phi = e * (r * A + k * B)            # <v2|g>
lg = e * r * A                       # <l|g> = <v1|g>
wg = e * k * B                       # <w|g>, w = v2 - v1 = kappa yh2
Phi = r * A + k * B
re = lambda z: sp.simplify((z + sp.conjugate(z)) / 2)
# general column (Prop 3.75(d) with 9f = n - U):  c(n - 3 - U) = |phi|^2 U - Re(conj(phi) <v1|g>)
gen_rhs = sp.simplify(phi * sp.conjugate(phi) * U - re(sp.conjugate(phi) * lg))
col_rhs = sp.expand(k * B * Phi - (1 - U) * Phi ** 2)        # EP-COLROW: c(n-3-U) = kappa B Phi - (1-U) Phi^2
print("COL substitution:", sp.simplify(sp.expand(gen_rhs) - col_rhs) == 0)
# general LOC/COL form Re(conj(phi)<w|g>) = kappa B Phi
print("Re(conj(phi)<w|g>) = kappa B Phi:", sp.simplify(re(sp.conjugate(phi) * wg) - k * B * Phi) == 0)
# u forms (EP-TAIL (ii) and R4-RK1-E8)
u1 = A ** 2 + B ** 2 + 4 * r * k * A * B
u2 = A ** 2 + (1 - 4 * k ** 2) * B ** 2 + 4 * k * B * Phi
u3 = (1 - 4 * nu) * A ** 2 + B ** 2 + 4 * r * A * Phi
print("u forms equal:", sp.simplify(u1 - u2) == 0, sp.simplify(u1 - u3) == 0)
# DEGPHI: 3 s sig = <l|g> - U phi = e^{i th} D,  D = (1-U)Phi - kappa B = sqrt(nu) A - U Phi
D = (1 - U) * Phi - k * B
print("3 s sig = e^{i th} D:", sp.simplify(lg - U * phi - e * D) == 0, " D = sqrt(nu)A - U Phi:", sp.simplify(D - (r * A - U * Phi)) == 0)
# first row: c(3 - 9f) = Re(conj(3 s sig) phi) -> c(n-3-U) = -Phi D
print("-Phi D = kappa B Phi - (1-U)Phi^2:", sp.simplify(-Phi * D - col_rhs) == 0)

# psi(n): inf over U in [0,1) of max{(n-3-U)^2/((n-U)U), (n-3-U)^2/((9-n+U)(1-U))}
Us = sp.symbols('U', positive=True)
for nn in range(4, 10):
    f1 = (nn - 3 - Us) ** 2 / ((nn - Us) * Us)
    f2 = (nn - 3 - Us) ** 2 / ((9 - nn + Us) * (1 - Us))
    cross = sp.Rational(9 - nn, 8)
    cands = [cross] if 0 < cross < 1 else []
    for crit in sp.solve(sp.diff(f2, Us), Us):
        if crit.is_real and cross <= crit < 1: cands.append(crit)
    for crit in sp.solve(sp.diff(f1, Us), Us):
        if crit.is_real and 0 < crit <= cross: cands.append(crit)
    vals = [(sp.nsimplify(cc), sp.simplify(sp.Max(f1.subs(Us, cc), f2.subs(Us, cc)))) for cc in cands]
    # numeric grid confirmation
    import numpy as np
    G = np.linspace(1e-7, 1 - 1e-7, 2_000_001)
    F = np.maximum((nn - 3 - G) ** 2 / ((nn - G) * G), (nn - 3 - G) ** 2 / ((9 - nn + G) * (1 - G)))
    print("n = %d: candidates %s ; grid min %.6f at U = %.5f" % (nn, vals, F.min(), G[F.argmin()]))
