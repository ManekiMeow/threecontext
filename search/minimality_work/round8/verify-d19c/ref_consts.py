"""Referee (verify-d19c): independent exact-rational verification of the numerical constants of D19C-UNC-A and
D19C-UNC-COUNT.  Square roots are enclosed by rationals via integer isqrt (no floating point anywhere), and every
operation is monotone in the right direction, so the bounds are rigorous.
A(u)^2 = om^2 + om*eta - eta^2 + 2 eta sqrt((3/4) om^2 + om*eta - eta^2), om^2 = (8+u)/9, eta^2 = u/4."""
from fractions import Fraction as Fr
from math import isqrt
N = 10**30
def sqrt_lo(q):  # rational lower bound of sqrt(q), q >= 0 rational
    q = Fr(q); return Fr(isqrt((q.numerator * N * N) // q.denominator), N)
def sqrt_hi(q):
    q = Fr(q); return Fr(isqrt(-((-q.numerator * N * N) // q.denominator)) + 1, N)
def A2_hi(u):
    u = Fr(u); om2 = (8 + u) / 9; eta2 = u / 4
    om_hi, eta_hi = sqrt_hi(om2), sqrt_hi(eta2)
    ometa_hi = om_hi * eta_hi
    Q_hi = Fr(3, 4) * om2 + ometa_hi - eta2
    return om2 + ometa_hi - eta2 + 2 * eta_hi * sqrt_hi(Q_hi)
def A2_lo(u):
    u = Fr(u); om2 = (8 + u) / 9; eta2 = u / 4
    om_lo, eta_lo = sqrt_lo(om2), sqrt_lo(eta2)
    ometa_lo = om_lo * eta_lo
    Q_lo = Fr(3, 4) * om2 + ometa_lo - eta2
    return om2 + ometa_lo - eta2 + 2 * eta_lo * sqrt_lo(Q_lo)
# UNC-A: sqrt(2T)/2 * A(T) < sqrt(1-T)/6 at T = 9/200; square both sides (both positive):
T = Fr(9, 200)
lhs2_hi = (2 * T) / 4 * A2_hi(T)          # (sqrt(2T)/2)^2 A(T)^2
rhs2 = (1 - T) / 36
print("UNC-A: (sqrt(2T)/2 A(T))^2 <= %.12f < %.12f = (1-T)/36 : %s ; margin in squares %.3e"
      % (float(lhs2_hi), float(rhs2), lhs2_hi < rhs2, float(rhs2 - lhs2_hi)))
# UNC-COUNT table: U0 < R_e(U0) = (e/(e+1)) (1-U0)/(9 A(U0)^2); lower bound of R_e uses A2_hi
for e, U0 in ((1, Fr(45, 1000)), (2, Fr(57, 1000)), (3, Fr(63, 1000)), (4, Fr(67, 1000)), (5, Fr(69, 1000)),
              (6, Fr(70, 1000))):
    R_lo = Fr(e, e + 1) * (1 - U0) / (9 * A2_hi(U0))
    print("UNC-COUNT e >= %d excluded for U <= %s: R_e(U0) >= %.8f > U0 : %s (margin %.3e)"
          % (e, U0, float(R_lo), R_lo > U0, float(R_lo - U0)))
# bisection (floating, informational) for thresholds U*_e and the limit e -> infinity
import math
def A2f(u):
    om = math.sqrt((8 + u) / 9); eta = math.sqrt(u) / 2
    return om*om + om*eta - eta*eta + 2*eta*math.sqrt(0.75*om*om + om*eta - eta*eta)
def thr(fac):
    lo, hi = 0.0, 0.5
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid >= fac * (1 - mid) / (9 * A2f(mid)): hi = mid
        else: lo = mid
    return hi
print("thresholds U*_e:", ["%.5f" % thr(e / (e + 1)) for e in range(1, 8)], " limit: %.5f" % thr(1.0))
# monotonicity of A: d/d eta of (om^2 + om eta - eta^2) = om - 2 eta > 0 iff u < 1 (eta^2 = u/4 < om^2/4 = (8+u)/36)
print("A(0)^2 = 8/9 exactly:", A2_lo(0) <= Fr(8, 9) <= A2_hi(0))
# exact threshold remark of UNC-A (u = u' = T/2 ray): solve sqrt(T/2) A(T/2) = (1 - T/2)/6
def g(Tt):
    u = Tt / 2; return math.sqrt(u) * math.sqrt(A2f(u)) - (1 - u) / 6
lo, hi = 0.0, 0.2
for _ in range(200):
    mid = (lo + hi) / 2
    if g(mid) >= 0: hi = mid
    else: lo = mid
print("UNC-A remark: diagonal threshold u + u' = %.5f" % hi)
# off-diagonal scan of the finer Cauchy-Schwarz form to confirm the minimum is on the diagonal
best = 9
for k in range(0, 1001):
    r = k / 1000
    f = lambda t: math.sqrt(r*t)/2*math.sqrt(A2f((1-r)*t)) + math.sqrt((1-r)*t)/2*math.sqrt(A2f(r*t)) - 1.5*math.sqrt((1-r*t)*(1-(1-r)*t))/9
    lo, hi = 0.0, 0.5
    if f(hi) < 0: continue
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid) >= 0: hi = mid
        else: lo = mid
    best = min(best, hi)
print("UNC-A remark: min over rays of the C-S threshold = %.5f" % best)
