"""Exact rational sign checks in flat_density.md."""

import sympy as sp

p, t, z = sp.symbols("p t z")
a, b = sp.Rational(1, 5), sp.Rational(5, 2)
c, m = 3 * p, 6 - 3 / p
L = c - m
U, J = (3 * c - 2 * m - a - b) / (2 * L), (3 * L - b) / L
V = 1 + 2 * t - 3 * p
W = 1 + 6 * t - 9 * p * (1 + 2 * t) + 18 * p**2
S = (1 - t) * (1 + 3 * t - 4 * p) / (1 - p)
eta = b / (18 * p**2)
f = (
    W
    + a * V
    + b * S
    - 9
    * p**2
    * (2 * eta * (3 * t**2 - 2 * p * t) - eta**2 * (t - (1 - (1 - p) ** 3) * t**2))
)
assert sp.degree(f, t) == 2
half = sp.Rational(1, 2)
for label, g in [
    ("U", half - U),
    ("J", half - J),
    ("m U²", a - m * U**2),
    ("leading coefficient", -sp.Poly(f, t).LC()),
    ("discriminant", -sp.discriminant(f, t)),
]:
    h = sp.cancel(g.subs(p, (sp.Rational(4, 7) + sp.Rational(5, 8) * z) / (1 + z)))
    num, den = [sp.Poly(part, z) for part in h.as_numer_denom()]
    assert num.degree() == den.degree()
    assert all(v > 0 for poly in [num, den] for v in poly.all_coeffs())
    print(label, "OK")
