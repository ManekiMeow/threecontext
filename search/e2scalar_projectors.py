"""Exact checks for Lemma 82 (scalar-defect case): spectral projectors linear in Y and Z = Y^2.

In the scalar case Y = G - I has Y1 = 2*1 and eigenvalues 2/3, 1/3, -1 on the complement of 1 (Lemma 78).
A matrix of the form aY + bZ + cI + eJ acts on an eigenvector of Y with eigenvalue y as a*y + b*y^2 + c on the
complement of 1, and as 2a + 4b + c + 30e on 1. The three claimed projectors must therefore take the value 1 on
their own eigenvalue and 0 on the other three (including y = 2 on the all-ones vector).
Also checks the vertex windows of Lemma 82(b) and the real-case inverse identity on random aligned data.
usage: python3 search/e2scalar_projectors.py
"""
from fractions import Fraction as F
import math

import numpy as np

PROJ = {  # name: (coefficient of Y, of Z, of I, of J), target eigenvalue
    "P_-1": ((F(-9, 20), F(9, 20), F(1, 10), F(-1, 30)), F(-1)),
    "P_1/3": ((F(-3, 4), F(-9, 4), F(3, 2), F(3, 10)), F(1, 3)),
    "P_2/3": ((F(6, 5), F(9, 5), F(-3, 5), F(-3, 10)), F(2, 3)),
}
for name, ((a, b, c, e), target) in PROJ.items():
    vals = {y: a * y + b * y * y + c for y in (F(2, 3), F(1, 3), F(-1))}
    vals[F(2)] = 2 * a + 4 * b + c + 30 * e
    ok = all(v == (1 if y == target else 0) for y, v in vals.items())
    print(f"{name}: values on eigenvalues {dict((str(k), str(v)) for k, v in vals.items())}  correct: {ok}")
    assert ok
# (a) diagonal windows: Y_xx = 0, Z_xx = rho, J_xx = 1
lo, hi = F(0), F(10)
for name, ((a, b, c, e), _) in PROJ.items():
    # diag = b*rho + c + e in [0, 1]
    r0, r1 = (-(c + e)) / b, (1 - c - e) / b
    lo, hi = max(lo, min(r0, r1)), min(hi, max(r0, r1))
print("(a) rho_x window from the projector diagonals:", lo, hi)
assert (lo, hi) == (F(1, 2), F(4, 5))
# (b) sum_y |Z_xy|^2 = (7/9) rho + 4/9 against Cauchy-Schwarz with targets 10-dB, 10-dC, 9
for dB, dC in ((3, 3), (3, 4)):
    cs = F(1, 10 - dB) + F(1, 10 - dC)
    # (7/9)r + 4/9 - r^2 >= cs + (2-r)^2/9  <=>  10 r^2 - 11 r + 9 cs <= 0
    disc = 121 - 360 * cs
    rmax = (11 + math.sqrt(disc)) / 20
    print(f"(b) type ({dB},{dC}): rho in [{F(1, dB) + F(1, dC)}, {rmax:.4f}]")
# (d) real aligned data: Y_AB^{-1} = J - 9 Y_BC Y_CA when every block has triple product -1/9
rng = np.random.default_rng(1)
def frame():
    Q = np.linalg.qr(np.column_stack([np.ones(10) / np.sqrt(10), rng.normal(size=(10, 9))]))[0]
    return Q * np.sign(Q[0, 0])
UA, UB, UC = frame(), frame(), frame()
s, t, r = [1.0], [1.0], [1.0]
while len(s) < 10:
    u = rng.uniform(0.3, 1.2)
    # solve cos(u) cos(v) cos(u+v) = -1/9 for v by bisection on a bracket
    f = lambda v: math.cos(u) * math.cos(v) * math.cos(u + v) + 1 / 9
    vs = np.linspace(0, math.pi, 4001); fv = [f(v) for v in vs]
    ks = [i for i in range(4000) if fv[i] * fv[i + 1] < 0]
    if not ks:
        continue
    k = ks[0]
    a_, b_ = vs[k], vs[k + 1]
    for _ in range(80):
        m = (a_ + b_) / 2
        a_, b_ = (m, b_) if f(a_) * f(m) > 0 else (a_, m)
    v = (a_ + b_) / 2
    s.append(math.cos(u)); t.append(math.cos(v)); r.append(math.cos(u + v))
YAB = UA @ np.diag(s) @ UB.T; YBC = UB @ np.diag(t) @ UC.T; YCA = UC @ np.diag(r) @ UA.T
err = np.abs(np.linalg.inv(YAB) - (np.ones((10, 10)) - 9 * YBC @ YCA)).max()
print(f"(d) real aligned data: max |Y_AB^-1 - (J - 9 Y_BC Y_CA)| = {err:.1e}")
assert err < 1e-9
