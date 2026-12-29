"""R1-TAIL(f), x = 10: exact rational B&B for theta_AB + theta_AC + theta_BC < T on
   D10 = {0 < a <= 1/3, 0 < beta <= 1, 0 < nu < 1 : g = a + tau^2/nu + (beta+tau)^2/(1-nu) <= 1, nu_B + nu_C <= 1},
   nu_C = 3a/4 + tau^2/nu <= 3a/4 + (1-nu)/nu (x = 10: (i) is an equality, 3.97(d)), tau = 3a/(8 beta), nu_B = 3a/4 + beta^2.
   Usage: bb_tail_sum10.py p q."""
import sys, math
from fractions import Fraction as Fr
T = Fr(int(sys.argv[1]), int(sys.argv[2])); q = Fr(1, 4); F34 = Fr(3, 4)
def sqrt_up(x):
    r = Fr(math.sqrt(float(x))) * Fr(1000000000001, 1000000000000) + Fr(1, 10 ** 15)
    while r * r < x: r *= Fr(1000001, 1000000)
    return r
def sqmax(lo, hi): return max((lo - q) ** 2, (hi - q) ** 2)
def closed(a0, a1, b0, b1, n0, n1):
    tmin = 3 * a0 / (8 * b1)
    if a0 + tmin * tmin / n1 + (b0 + tmin) ** 2 / (1 - n0) > 1: return True
    nB0 = F34 * a0 + b0 * b0; nB1 = F34 * a1 + b1 * b1
    c0 = F34 * a0 + tmin * tmin / n1
    if nB0 + c0 > 1: return True
    if b0 > 0 and n0 > 0:
        tmax = 3 * a1 / (8 * b0); c1 = min(F34 * a1 + tmax * tmax / n0, 1 - nB0)
    else: c1 = 1 - nB0
    if n0 > 0: c1 = min(c1, F34 * a1 + (1 - n0) / n0)   # tau^2 <= (beta+tau)^2 <= (1 - nu) by (ii)
    ub = sqrt_up(sqmax(nB0, nB1) + F34 * a1) + sqrt_up(sqmax(c0, c1) + F34 * a1) + max(abs(n0 - q), abs(n1 - q))
    return ub < T
stack = [(Fr(0), Fr(1, 3), Fr(0), Fr(1), Fr(0), Fr(1))]; nbox = 0
while stack:
    box = stack.pop(); nbox += 1
    if closed(*box): continue
    w = [(box[1] - box[0]) * 3, box[3] - box[2], box[5] - box[4]]; k = w.index(max(w))
    if max(w) < Fr(1, 2 ** 21): print("FAILED near", [float(x) for x in box]); sys.exit(1)
    lo, hi = box[2 * k], box[2 * k + 1]; m = (lo + hi) / 2
    b1 = list(box); b1[2 * k + 1] = m; b2 = list(box); b2[2 * k] = m
    stack += [tuple(b1), tuple(b2)]
print("PROVED (x = 10): theta_AB + theta_AC + theta_BC < %s = %.4f; boxes: %d" % (T, float(T), nbox))
