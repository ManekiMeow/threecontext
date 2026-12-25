"""Referee (round 8, r2gap): (1) rigorous exact-rational re-computation of R2G-TOP's maximum (independent of mpmath);
(2) exact Fraction checks of the R2G-SMALL2 thresholds; (3) random test of the von Neumann step; (4) constrained hunt for
violations of R2G-TOP-INEQ in the relaxed model (L in C^m + R1, B1, C1 in R1, Re tr(P_L P_B1 P_C1) + (3/8)eps = -1/8)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from fractions import Fraction as Fr
from math import isqrt
import numpy as np
from scipy.optimize import minimize
# (1) exact rational bisection. f(x,y) = (1-4x^2-4y^2)/(4-4y^2), decreasing in x and y; region x+x^2+y+y^2 >= 7/12, 0<=x<=y<=1/2.
SC = 10 ** 30
def sqrt_lo(q):  # rational lower bound of sqrt(q), q >= 0 rational
    return Fr(isqrt(q.numerator * SC * SC // q.denominator), SC)
def sqrt_hi(q):
    return Fr(isqrt(q.numerator * SC * SC // q.denominator) + 1, SC)
def xmin_lo(c):  # lower bound of the positive root of x^2 + x = c (0 if c <= 0)
    if c <= 0: return Fr(0)
    return max(Fr(0), (sqrt_lo(1 + 4 * c) - 1) / 2)
f = lambda x, y: (1 - 4 * x * x - 4 * y * y) / (4 - 4 * y * y)
seven12 = Fr(7, 12)
# y0: 2(y+y^2) = 7/12 -> y0 = (-1+sqrt(13/6))/2; use a rational LOWER bound of y0
y0lo = (sqrt_lo(Fr(13, 6)) - 1) / 2
stack = [(y0lo, Fr(1, 2))]; cnt = 0; best = Fr(0); target = Fr(1479, 10000)
while stack:
    lo, hi = stack.pop(); cnt += 1
    xl = xmin_lo(seven12 - hi - hi * hi)
    u = f(xl, lo)
    if u < target: best = max(best, u); continue
    if hi - lo < Fr(1, 10 ** 12): print("FAIL at", float(lo)); sys.exit(1)
    mid = (lo + hi) / 2; stack += [(lo, mid), (mid, hi)]
print("(1) exact rational bisection over y in [y0_lo, 1/2]: %d intervals, all upper bounds < 0.1479, largest %.10f" % (cnt, float(best)))
ys = np.linspace(0.2359, 0.5, 400001); c = 7 / 12 - ys - ys ** 2; xs = np.where(c > 0, (-1 + np.sqrt(1 + 4 * np.maximum(c, 0))) / 2, 0)
ok = xs <= ys + 1e-15; fv = np.where(ok, (1 - 4 * xs ** 2 - 4 * ys ** 2) / (4 - 4 * ys ** 2), -1)
i = fv.argmax(); print("    numerical max on the curve %.7f at y = %.5f, x = %.5f" % (fv[i], ys[i], xs[i]))
# (2) exact thresholds of R2G-SMALL2
for tau in (Fr(53, 100), Fr(21, 40), Fr(13, 25), Fr(103, 200), Fr(41, 80)):
    a = seven12 - tau
    for m, e in {Fr(41, 80): ((1, Fr(104, 15625)), (2, Fr(167, 50000))), Fr(103, 200): ((1, Fr(6197, 10 ** 6)), (2, Fr(3109, 10 ** 6))),
                 Fr(13, 25): ((1, Fr(2663, 500000)), (2, Fr(2671, 10 ** 6))), Fr(21, 40): ((1, Fr(4521, 10 ** 6)), (2, Fr(1133, 500000))),
                 Fr(53, 100): ((1, Fr(3781, 10 ** 6)), (2, Fr(947, 500000)))}[tau]:
        l1 = Fr(3, 4) * e * (m + Fr(3, 4) * e); l2 = Fr(3, 4) * m * e
        # also the exact root, for information
        import math
        root = (-(m) + math.sqrt(m * m + 4 * (3 / 4) * float(a * a) * 4 / 3)) / (2 * 3 / 4) if False else None
        print("(2) tau1=%s m=%d e=%s: (3/4)e(m+3e/4) <= a^2: %s, (3/4)m e <= a^2: %s, slack %.3e" % (tau, m, e, l1 <= a * a, l2 <= a * a, float(a * a - l1)))
# exact real root of (3/4)e(m+3e/4) = a^2 for tau1 = 41/80, for comparison
a = float(seven12 - Fr(41, 80))
for m in (1, 2):
    # (9/16) e^2 + (3m/4) e - a^2 = 0
    A_, B_, C_ = 9 / 16, 3 * m / 4, -a * a; print("    root tau1=41/80 m=%d: %.8f" % (m, (-B_ + np.sqrt(B_ * B_ - 4 * A_ * C_)) / (2 * A_)))
# (3) + (4)
rng = np.random.default_rng(11)
def orth(M): q, r = np.linalg.qr(M); return q
P = lambda Q: Q @ Q.conj().T
def unpack(v, m, n1, k):
    i = 0; out = []
    for (rows, cols) in ((m + n1, 2), (n1, 2), (n1, k)):
        sz = rows * cols; a = v[i:i + sz].reshape(rows, cols); b = v[i + sz:i + 2 * sz].reshape(rows, cols); i += 2 * sz
        out.append(orth(a + 1j * b))
    return out
def quantities(v, m, n1, k):
    L, B1, C1 = unpack(v, m, n1, k)
    Gam = L[:m]; J = L[m:]; eps = np.trace(Gam.conj().T @ Gam).real
    PL = P(J); PB1, PC1 = P(B1), P(C1)
    t = -np.trace(J.conj().T @ PB1 @ PC1 @ J).real
    kap = np.clip(np.linalg.svd(B1.conj().T @ C1, compute_uv=False), 0, 1); d = np.abs(kap - .5)
    g = np.sort(np.linalg.eigvalsh(Gam.conj().T @ Gam))
    return eps, t, d, g
worst = -1
for it in range(20000):
    m = rng.integers(1, 3); k = rng.integers(2, 5); n1 = k + rng.integers(2, 5)
    v = rng.normal(size=2 * ((m + n1) * 2 + n1 * 2 + n1 * k)) * np.concatenate([np.full(2 * (m + n1) * 2, 1.0), np.ones(2 * (n1 * 2 + n1 * k))])
    sc = rng.uniform(0, 3); v[: 2 * (m + n1) * 2] *= 1  # keep generic
    eps, t, d, g = quantities(v, m, n1, k); x_, y_ = d.min(), d.max()
    worst = max(worst, 2 * t - (1 - g[0]) * (0.25 - x_ ** 2) - (1 - g[1]) * (0.25 - y_ ** 2))
print("(3) von Neumann step 2t <= (1-g1)amax + (1-g2)amin on 20000 random configurations: max(lhs - rhs) = %.3e" % worst)
best = -9; bestrec = None
for st in range(int(os.environ.get("NST", "40"))):
    m = 1 + st % 2; k = 2 + (st // 2) % 3; n1 = k + 2
    nv = 2 * ((m + n1) * 2 + n1 * 2 + n1 * k)
    obj = lambda v: -(lambda q: q[0] * (1 - q[2].max() ** 2) - (0.25 - (q[2] ** 2).sum()))(quantities(v, m, n1, k))
    con = {"type": "eq", "fun": lambda v: (lambda q: -q[1] + 0.375 * q[0] + 0.125)(quantities(v, m, n1, k))}
    v0 = rng.normal(size=nv)
    try:
        r = minimize(obj, v0, constraints=[con], method="SLSQP", options={"maxiter": 400, "ftol": 1e-12})
    except Exception as ex:
        continue
    q = quantities(r.x, m, n1, k); cv = abs(-q[1] + 0.375 * q[0] + 0.125)
    if cv < 1e-8:
        val = q[0] * (1 - q[2].max() ** 2) - (0.25 - (q[2] ** 2).sum())
        if val > best: best = val; bestrec = (m, k, q[0], q[2], q[3])
print("(4) constrained hunt (max of eps(1-y^2) - (1/4 - q^2) subject to the constraint): best %.3e at m,k,eps,|d|,g = %s" % (best, bestrec))
