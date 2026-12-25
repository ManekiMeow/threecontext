"""R1-TAIL(d): exact rational branch-and-bound.  Claim: on the rank-one seven-plane tail domain
   D = {0 < a <= 1/3, 0 < beta <= 1, 0 < nu < 1 :  a + tau^2/nu + (beta+tau)^2/(1-nu) <= 1},  tau = 3a/(8 beta),
one has min(theta_AB^2, theta_BC^2) < t^2, theta_AB^2 = (3a/4 + beta^2 - 1/4)^2 + 3a/4, theta_BC^2 = (nu - 1/4)^2.
(The constraint is necessary: constraints (i) tau^2 <= nu (nu_C - 3a/4) and (ii) (beta+tau)^2 <= (1-nu)(1-nu_C-a/4)
 of entry 2 admit a nu_C iff it holds.)  All arithmetic in Fractions (exact); box bounds by monotonicity:
   g >= a0 + tmin^2/nu1 + (beta0 + tmin)^2/(1 - nu0),  tmin = 3 a0/(8 beta1);
   theta_AB^2 <= max((nB0 - 1/4)^2, (nB1 - 1/4)^2) + 3 a1/4,  nB in [3a0/4 + beta0^2, 3a1/4 + beta1^2];
   theta_BC^2 <= max((nu0 - 1/4)^2, (nu1 - 1/4)^2).
A box is closed if g_low > 1 (infeasible) or one of the two upper bounds is < t^2. Usage: bb_tail_r1.py p q (t = p/q)."""
import sys
from fractions import Fraction as Fr
t = Fr(int(sys.argv[1]), int(sys.argv[2])); t2 = t * t
q = Fr(1, 4)
def closed(a0, a1, b0, b1, n0, n1):
    ubBC = max((n0 - q) ** 2, (n1 - q) ** 2)
    if ubBC < t2: return True
    nB0 = Fr(3, 4) * a0 + b0 * b0; nB1 = Fr(3, 4) * a1 + b1 * b1
    lo = Fr(0) if nB0 <= q <= nB1 else min((nB0 - q) ** 2, (nB1 - q) ** 2)
    ubAB = max((nB0 - q) ** 2, (nB1 - q) ** 2) + Fr(3, 4) * a1
    if ubAB < t2: return True
    assert n0 < 1
    tmin = Fr(3) * a0 / (8 * b1)
    g = a0 + tmin * tmin / n1 + (b0 + tmin) ** 2 / (1 - n0)
    return g > 1
stack = [(Fr(0), Fr(1, 3), Fr(0), Fr(1), Fr(0), Fr(1))]
nbox = 0; maxdepth = 0
while stack:
    box = stack.pop(); nbox += 1
    if closed(*box): continue
    a0, a1, b0, b1, n0, n1 = box
    # split the widest (scaled) side
    w = [(a1 - a0) * 3, (b1 - b0), (n1 - n0)]
    k = w.index(max(w))
    if max(w) < Fr(1, 2 ** 22):
        print("FAILED near", [float(x) for x in box]); sys.exit(1)
    if k == 0: m = (a0 + a1) / 2; stack += [(a0, m, b0, b1, n0, n1), (m, a1, b0, b1, n0, n1)]
    elif k == 1: m = (b0 + b1) / 2; stack += [(a0, a1, b0, m, n0, n1), (a0, a1, m, b1, n0, n1)]
    else: m = (n0 + n1) / 2; stack += [(a0, a1, b0, b1, n0, m), (a0, a1, b0, b1, m, n1)]
print("PROVED: min(theta_AB, theta_BC) < %s = %.6f on D; boxes examined: %d" % (t, float(t), nbox))
