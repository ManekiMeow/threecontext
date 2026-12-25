"""R1-TAIL(f): exact rational B&B for theta_AB + theta_AC + theta_BC < T on the rank-one seven-plane tail domain
   D4 = {0 < a <= 1/3, 0 < beta <= 1, 0 < nu < 1, 0 <= nu_C <= 1 :
         (i) tau^2 <= nu (nu_C - 3a/4),  (ii) (beta + tau)^2 <= (1 - nu)(1 - nu_C - a/4),  (iii) nu_B + nu_C <= 1},
   tau = 3a/(8 beta), nu_B = 3a/4 + beta^2;  theta_AB^2 = (nu_B - 1/4)^2 + 3a/4, theta_AC^2 = (nu_C - 1/4)^2 + 3a/4,
   theta_BC = |nu - 1/4|.  ((i),(ii): entry 2; (iii): 3.74(d).)  Fractions throughout; square roots bounded above by a
   rational r with r^2 >= x verified exactly.  Usage: bb_tail_sum.py p q (T = p/q)."""
import sys, math
from fractions import Fraction as Fr
T = Fr(int(sys.argv[1]), int(sys.argv[2])); q = Fr(1, 4); F34 = Fr(3, 4)
def sqrt_up(x):
    r = Fr(math.sqrt(float(x))) * Fr(1000000000001, 1000000000000) + Fr(1, 10 ** 15)
    while r * r < x: r *= Fr(1000001, 1000000)
    return r
def sqmax(lo, hi):  # max of (v - 1/4)^2 over [lo, hi]
    return max((lo - q) ** 2, (hi - q) ** 2)
def closed(a0, a1, b0, b1, n0, n1, c0, c1):
    tmin = 3 * a0 / (8 * b1)
    if tmin * tmin > n1 * (c1 - F34 * a0): return True
    if (b0 + tmin) ** 2 > (1 - n0) * (1 - c0 - a0 / 4): return True
    nB0 = F34 * a0 + b0 * b0; nB1 = F34 * a1 + b1 * b1
    if nB0 + c0 > 1: return True
    ub = sqrt_up(sqmax(nB0, nB1) + F34 * a1) + sqrt_up(sqmax(c0, c1) + F34 * a1) + max(abs(n0 - q), abs(n1 - q))
    return ub < T
stack = [(Fr(0), Fr(1, 3), Fr(0), Fr(1), Fr(0), Fr(1), Fr(0), Fr(1))]; nbox = 0
while stack:
    box = stack.pop(); nbox += 1
    if closed(*box): continue
    w = [(box[1] - box[0]) * 3, box[3] - box[2], box[5] - box[4], box[7] - box[6]]; k = w.index(max(w))
    if max(w) < Fr(1, 2 ** 20): print("FAILED near", [float(x) for x in box]); sys.exit(1)
    lo, hi = box[2 * k], box[2 * k + 1]; m = (lo + hi) / 2
    b1 = list(box); b1[2 * k + 1] = m; b2 = list(box); b2[2 * k] = m
    stack += [tuple(b1), tuple(b2)]
print("PROVED: theta_AB + theta_AC + theta_BC < %s = %.4f on D4; boxes: %d" % (T, float(T), nbox))
