"""Referee's independent exact branch-and-bound for R1-TAIL-BB (d), (e), (f).
Variables (a, beta, nu) in [0,1/3] x [0,1] x [lo_nu, 1]; tau = 3a/(8 beta).
Necessary conditions (re-derived by the referee):
  (i)  tau^2 <= nu (nu_C - 3a/4)              [Cauchy-Schwarz in C_1; equality for x = 10]
  (ii) (beta + tau)^2 <= (1 - nu)(1 - nu_C - a/4)  [Cauchy-Schwarz in C_1^perp]
  (iii) nu_B + nu_C <= 1, nu_B = 3a/4 + beta^2.
Modes:  d  t       : prove min(theta_AB, theta_BC) < t           (nu_C only has to exist)
        e  t numin : prove theta_AB < t when nu >= numin
        f  T       : x = 10, nu_C = 3a/4 + tau^2/nu exactly, prove sum of three theta < T
All decisions in exact rational arithmetic; square roots bounded above via integer isqrt.
Splitting: bisect ALL three coordinates (8 children), unlike the attack code."""
import sys
from fractions import Fraction as Fr
from math import isqrt
Q = Fr(1, 4); F34 = Fr(3, 4); INF = None
def sqrt_up(x):
    k = 40; n = (x.numerator << (2 * k)) // x.denominator
    return Fr(isqrt(n) + 1, 1 << k)
def sqmax(lo, hi):   # max (v - 1/4)^2 on [lo, hi]
    return max((lo - Q) ** 2, (hi - Q) ** 2)
def taurange(a0, a1, b0, b1):
    tmin = 3 * a0 / (8 * b1)
    tmax = INF if b0 == 0 else 3 * a1 / (8 * b0)
    return tmin, tmax
def nuC_range(a0, a1, b0, b1, n0, n1):
    tmin, tmax = taurange(a0, a1, b0, b1)
    lo = F34 * a0 + tmin * tmin / n1                                  # from (i)
    hi = 1 - a0 / 4 - (b0 + tmin) ** 2 / (1 - n0)                     # from (ii)
    hi = min(hi, 1 - (F34 * a0 + b0 * b0))                            # from (iii)
    return lo, hi, tmin, tmax
def infeasible(a0, a1, b0, b1, n0, n1):
    lo, hi, tmin, tmax = nuC_range(a0, a1, b0, b1, n0, n1)
    return lo > hi
def closed(mode, par, box):
    a0, a1, b0, b1, n0, n1 = box
    if infeasible(*box): return True
    nB0 = F34 * a0 + b0 * b0; nB1 = F34 * a1 + b1 * b1
    thAB2 = sqmax(nB0, nB1) + F34 * a1
    if mode == 'd':
        t2 = par[0] ** 2
        return thAB2 < t2 or sqmax(n0, n1) < t2
    if mode == 'e':
        return thAB2 < par[0] ** 2
    if mode == 'f':
        lo, hi, tmin, tmax = nuC_range(*box)
        if n0 > 0:
            # x = 10: nu_C = 3a/4 + tau^2/nu; and tau^2 <= (beta+tau)^2 <= (1-nu)(1-nu_C-a/4) <= 1-nu by (ii)
            t2max = (1 - n0) if tmax is None else min(tmax * tmax, 1 - n0)
            hi = min(hi, F34 * a1 + t2max / n0)
        if lo > hi: return True
        ub = sqrt_up(thAB2) + sqrt_up(sqmax(lo, hi) + F34 * a1) + max(abs(n0 - Q), abs(n1 - Q))
        return ub < par[0]
def run(mode, par, numin=Fr(0), minw=Fr(1, 1 << 20)):
    stack = [(Fr(0), Fr(1, 3), Fr(0), Fr(1), numin, Fr(1))]; nbox = 0
    while stack:
        box = stack.pop(); nbox += 1
        if box[4] >= 1: raise SystemExit("bad box")
        if closed(mode, par, box): continue
        a0, a1, b0, b1, n0, n1 = box
        if max(3 * (a1 - a0), b1 - b0, n1 - n0) < minw:
            print("FAILED near", [float(v) for v in box]); return False, nbox
        am, bm, nm = (a0 + a1) / 2, (b0 + b1) / 2, (n0 + n1) / 2
        for (x0, x1) in ((a0, am), (am, a1)):
            for (y0, y1) in ((b0, bm), (bm, b1)):
                for (z0, z1) in ((n0, nm), (nm, n1)):
                    stack.append((x0, x1, y0, y1, z0, z1))
    return True, nbox
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'd':
        t = Fr(sys.argv[2]); ok, n = run('d', (t,))
    elif mode == 'e':
        t = Fr(sys.argv[2]); numin = Fr(sys.argv[3]); ok, n = run('e', (t,), numin)
    else:
        T = Fr(sys.argv[2]); ok, n = run('f', (T,))
    print(mode, sys.argv[2:], "PROVED" if ok else "NOT PROVED", "boxes", n)
