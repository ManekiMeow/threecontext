"""Independent exact (Fraction) re-evaluation of AL-NI's corollary.
For a box kappa_j in [lo, hi] (q decreasing on [1/2,1], increasing on [0,1/2]):
  q_- >= min(q(lo), q(hi)) ; c_- >= q_-/(1+q_-) ; F_Y <= (1-lo)/(1+lo) ; F_Z <= hi/(1+hi) ;
  B_Y <= (81/50) * 9 * max|k^2 - 4/9|^2  (t = 4/9) ; B_Z <= (9/32) * 9 * max|k - 1/3|^2 (t = 1/3) ; in general for any t:
  B_Y <= 9 max_k (k^2 - t)^2 / (2 (1-t)^2), B_Z <= 9 max_k (k - t)^2 / (2 (1+t)^2) (max over the box endpoints, convex).
Criterion with n: F < (n+1) c_- and (45 - S*C(n,2)) c_-^2 > B (S = |Y| or |Z| = 12)."""
from fractions import Fraction as Fr
def q(k): return k * (1 - k) / 2
def crit(lo, hi, side, n, S=12, t=None):
    qm = min(q(lo), q(hi)); cm = qm / (1 + qm)
    if side == 'Y':
        F = (1 - lo) / (1 + lo); t = Fr(4, 9) if t is None else t
        B = 9 * max((lo * lo - t) ** 2, (hi * hi - t) ** 2) / (2 * (1 - t) ** 2)
    else:
        F = hi / (1 + hi); t = Fr(1, 3) if t is None else t
        B = 9 * max((lo - t) ** 2, (hi - t) ** 2) / (2 * (1 + t) ** 2)
    unc = 45 - S * n * (n - 1) // 2
    ok = F < (n + 1) * cm and unc > 0 and unc * cm * cm > B
    return ok, F, (n + 1) * cm, unc * cm * cm, B
c23 = Fr(2, 3); c13 = Fr(1, 3)
print("near 2/3, d = 79/1000, n=2, Y:", [float(x) if not isinstance(x, bool) else x for x in crit(c23 - Fr(79, 1000), c23 + Fr(79, 1000), 'Y', 2)])
print("near 2/3, d = 80/1000, n=2, Y:", [float(x) if not isinstance(x, bool) else x for x in crit(c23 - Fr(80, 1000), c23 + Fr(80, 1000), 'Y', 2)])
print("near 1/3, d = 118/1000, n=3, Z:", [float(x) if not isinstance(x, bool) else x for x in crit(c13 - Fr(118, 1000), c13 + Fr(118, 1000), 'Z', 3)])
print("near 1/3, d = 119/1000, n=3, Z:", [float(x) if not isinstance(x, bool) else x for x in crit(c13 - Fr(119, 1000), c13 + Fr(119, 1000), 'Z', 3)])
print("rounded box [0.215, 0.451], n=3, Z:", [float(x) if not isinstance(x, bool) else x for x in crit(Fr(215, 1000), Fr(451, 1000), 'Z', 3)])
print("near 1/3, d = 49/1000, n=2, Z:", [float(x) if not isinstance(x, bool) else x for x in crit(c13 - Fr(49, 1000), c13 + Fr(49, 1000), 'Z', 2)])
print("near 2/3, d = 52/1000, n=3, Y:", [float(x) if not isinstance(x, bool) else x for x in crit(c23 - Fr(52, 1000), c23 + Fr(52, 1000), 'Y', 3)])
print("d=0 (isoclinic 2/3), n=2, Y:", [float(x) if not isinstance(x, bool) else x for x in crit(c23, c23, 'Y', 2)])
# finer thresholds (bisection on exact criterion, symmetric boxes)
def thr(center, side, n):
    lo, hi = Fr(0), Fr(1, 6)
    for _ in range(40):
        mid = (lo + hi) / 2
        if crit(center - mid, center + mid, side, n)[0]: lo = mid
        else: hi = mid
    return float(lo)
print("exact thresholds (t fixed as in the claim): Y near 2/3 n=2: %.5f ; Z near 1/3 n=3: %.5f ; Z near 1/3 n=2: %.5f" % (
    thr(c23, 'Y', 2), thr(c13, 'Z', 3), thr(c13, 'Z', 2)))
# monotonicity sanity on a fine grid of the symmetric boxes
for center, side, n, dmax in ((c23, 'Y', 2, Fr(79, 1000)), (c13, 'Z', 3, Fr(118, 1000))):
    ok = all(crit(center - Fr(i, 10000), center + Fr(i, 10000), side, n)[0] for i in range(0, int(dmax * 10000) + 1))
    print("all grid points d = i/10000 <= %s satisfy the criterion (%s side, n=%d):" % (float(dmax), side, n), ok)
