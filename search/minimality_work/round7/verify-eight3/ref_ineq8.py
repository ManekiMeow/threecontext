r"""Referee: stress tests of the inequality steps whose hypotheses never occur in genuine realizations.
(1) E8-TWO-A: two X-events with 0 < c_x < 1/9 and |phi_x|^2 <= 1-9c_x (C8-F); the (R) first component
    sum_x c_x(3 + r conj f_x) = 1 forces r = (1-3m)/conj(F), F = sum s_x phi_x.  Claim: |r|^2 >= 3, i.e. c_a <= 1/12
    (|r|^2 = u_a/c_a = (1-9c_a)/c_a).  Also |N| = 3: claim only m < 1/3 (=> Q < nu, a non-rigid).
(2) E8-NU: g(t) = t + 4nu(1-nu-t)/(1-t) <= 4nu(1-nu) on [0,1-nu] for nu >= 1/2; root of 4nu(1-nu) = 1/50.
(3) E8-IRR: random real data satisfying c(n-3-U) + (1-U)|phi|^2 = chi Re(phi conj b) (solve for c), n >= 4, U < 1."""
import numpy as np
rng = np.random.default_rng(7)
S = 2_000_000
c = rng.uniform(0, 1 / 9, (S, 2)); s = np.sqrt(c)
rad = np.sqrt(1 - 9 * c) * np.sqrt(rng.uniform(0, 1, (S, 2))) ; rad[: S // 2] = np.sqrt(1 - 9 * c[: S // 2])  # half on the C8-F boundary
ph = np.exp(2j * np.pi * rng.uniform(0, 1, (S, 2))); ph[: S // 4] = 1.0   # aligned phases maximise |F|
phi = rad * ph; F = (s * phi).sum(1); m = c.sum(1)
r2 = (1 - 3 * m) ** 2 / abs(F) ** 2
print("(1) TWO-A: min |r|^2 over %d samples = %.6f (claim >= 3)" % (S, r2.min()))
ca = 1 / (9 + r2); print("    max c_a = 1/(9+|r|^2) = %.6f (claim <= 1/12 = %.6f)" % (ca.max(), 1 / 12))
# extremal analytic: c_x = c, phi aligned on boundary: |F| = 2 sqrt(c(1-9c)); minimise (1-6c)^2/(4c(1-9c))
cc = np.linspace(1e-6, 1 / 9 - 1e-9, 2_000_001); val = (1 - 6 * cc) ** 2 / (4 * cc * (1 - 9 * cc))
print("    analytic symmetric family: min %.9f at c_x = %.6f (equality 3 at 9c_x = (1-cos t)/2, t = 2pi/3 -> c_x = 1/12)" % (val.min(), cc[val.argmin()]))
# (2)
nu = np.linspace(0.5, 0.9999, 2000); worst = -np.inf
for v in nu:
    t = np.linspace(0, 1 - v, 4001); g = t + 4 * v * (1 - v - t) / (1 - t); worst = max(worst, (g - 4 * v * (1 - v)).max())
print("(2) E8-NU: max over grid of g(t) - g(0) = %.3e (claim <= 0); root (1+sqrt(.98))/2 = %.7f, 4nu(1-nu) there = %.6f" % (worst, (1 + np.sqrt(.98)) / 2, 4 * ((1 + np.sqrt(.98)) / 2) * (1 - (1 + np.sqrt(.98)) / 2)))
# (3)
T = 1_000_000; n = rng.integers(4, 10, T); U = rng.uniform(0, 1, T) * 0.999; chi = rng.uniform(0, 1, T)
p = rng.normal(size=T); b = rng.normal(size=T)
cval = (chi * p * b - (1 - U) * p ** 2) / (n - 3 - U)
ok = cval > 0
c3, n3, U3, p3, b3, ch3 = cval[ok], n[ok], U[ok], p[ok], b[ok], chi[ok]
e1 = (abs(p3) * (1 - U3) - ch3 * abs(b3)).max(); e2 = (4 * c3 * (1 - U3) ** 2 - 4 * c3 * (n3 - 3 - U3) * (1 - U3)).max()
e3 = (4 * c3 * (n3 - 3 - U3) * (1 - U3) - ch3 ** 2 * b3 ** 2).max()
print("(3) IRR on %d admissible samples: max |phi|(1-U)-chi|b| = %.3e (<0), max 4c(1-U)^2-4c(n-3-U)(1-U) = %.3e (<=0), max 4c(n-3-U)(1-U)-chi^2 b^2 = %.3e (<=0)" % (ok.sum(), e1, e2, e3))
