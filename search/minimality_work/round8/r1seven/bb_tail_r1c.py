"""R1-TAIL(e): exact rational B&B.  On D(nu_min) = {0 < a <= 1/3, 0 < beta <= 1, nu_min <= nu < 1,
   a + tau^2/nu + (beta+tau)^2/(1-nu) <= 1}, tau = 3a/(8 beta):  theta_AB^2 = (3a/4 + beta^2 - 1/4)^2 + 3a/4 < t^2.
Usage: bb_tail_r1c.py p q r s  (t = p/q, nu_min = r/s).  Same monotone box bounds as bb_tail_r1.py."""
import sys
from fractions import Fraction as Fr
t = Fr(int(sys.argv[1]), int(sys.argv[2])); t2 = t * t; numin = Fr(int(sys.argv[3]), int(sys.argv[4]))
q = Fr(1, 4)
def closed(a0, a1, b0, b1, n0, n1):
    nB0 = Fr(3, 4) * a0 + b0 * b0; nB1 = Fr(3, 4) * a1 + b1 * b1
    if max((nB0 - q) ** 2, (nB1 - q) ** 2) + Fr(3, 4) * a1 < t2: return True
    tmin = Fr(3) * a0 / (8 * b1)
    return a0 + tmin * tmin / n1 + (b0 + tmin) ** 2 / (1 - n0) > 1
stack = [(Fr(0), Fr(1, 3), Fr(0), Fr(1), numin, Fr(1))]; nbox = 0
while stack:
    box = stack.pop(); nbox += 1
    if closed(*box): continue
    a0, a1, b0, b1, n0, n1 = box
    w = [(a1 - a0) * 3, (b1 - b0), (n1 - n0)]; k = w.index(max(w))
    if max(w) < Fr(1, 2 ** 22): print("FAILED near", [float(x) for x in box]); sys.exit(1)
    if k == 0: m = (a0 + a1) / 2; stack += [(a0, m, b0, b1, n0, n1), (m, a1, b0, b1, n0, n1)]
    elif k == 1: m = (b0 + b1) / 2; stack += [(a0, a1, b0, m, n0, n1), (a0, a1, m, b1, n0, n1)]
    else: m = (n0 + n1) / 2; stack += [(a0, a1, b0, b1, n0, m), (a0, a1, b0, b1, m, n1)]
print("PROVED: theta_AB < %s = %.4f whenever nu_BC >= %s = %.4f; boxes: %d" % (t, float(t), numin, float(numin), nbox))
