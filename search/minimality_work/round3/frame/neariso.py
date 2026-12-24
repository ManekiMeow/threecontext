"""Near-isoclinic aligned windows (entry 10).  All kappa_j in [k-, k+]:
 c_a in [t-/(2+t-), t+/(2+t+)] (t = kappa(1-kappa) range), f_A(z) in [k-/(1+k-), k+/(1+k+)],
 f_A(y) in [(1-k+)/(1+k+), (1-k-)/(1+k-)].  |N| in [f_min/c_max, f_max/c_min]."""
import numpy as np
def ranges(km, kp):
    ks = np.linspace(km, kp, 2001); t = ks * (1 - ks)
    cmin, cmax = t.min() / (2 + t.min()), t.max() / (2 + t.max())
    fz = (km / (1 + km), kp / (1 + kp)); fy = ((1 - kp) / (1 + kp), (1 - km) / (1 + km))
    return cmin, cmax, fz, fy
# window around 1/3: Z-neighbourhood size strictly between 2 and 3
best = 0
for d in np.linspace(0, 0.1, 10001):
    cmin, cmax, fz, fy = ranges(1/3 - d, 1/3 + d)
    if fz[0] / cmax > 2 and fz[1] / cmin < 3: best = d
    else: break
print("kappa ~ 1/3: |N_A(z)| in (2,3) for all kappa_j in [1/3 - d, 1/3 + d], d up to %.4f" % best)
cmin, cmax, fz, fy = ranges(1/3 - best, 1/3 + best); print("   at that d: |N_A(z)| in [%.4f, %.4f]" % (fz[0]/cmax, fz[1]/cmin))
# window around 2/3: Y-neighbourhood size in (1,3) => = 2, and (K^2)_ab > 0 for all pairs
best = 0
for d in np.linspace(0, 0.1, 10001):
    km, kp = 2/3 - d, 2/3 + d
    cmin, cmax, fz, fy = ranges(km, kp)
    k0 = np.sqrt((km**2 + kp**2) / 2); d2 = max(abs(kp**2 - k0**2), abs(km**2 - k0**2))
    ok = fy[0] / cmax > 1 and fy[1] / cmin < 3 and (1 - k0**2) * cmin > d2
    if ok: best = d
    else: break
km, kp = 2/3 - best, 2/3 + best; cmin, cmax, fz, fy = ranges(km, kp)
print("kappa ~ 2/3: |N_A(y)| = 2 and all 45 pairs Y-covered for kappa_j in [2/3 - d, 2/3 + d], d up to %.4f" % best)
print("   at that d: |N_A(y)| in [%.4f, %.4f], c in [%.4f, %.4f]" % (fy[0]/cmax, fy[1]/cmin, cmin, cmax))
