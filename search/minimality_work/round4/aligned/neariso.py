"""Near-isoclinic exclusion (entry 11): exact criteria evaluated with Fractions on a grid of delta.
Box near 2/3: kappa_j in [2/3-d, 2/3+d].  q(k) = k(1-k)/2, c_- = q_-/(1+q_-), q_- >= q(2/3+d).
  (Y1) F_Y = (1-k_-)/(1+k_-) <= (1/3+d)/(5/3-d) < 3 c_-   => every Y-event has exactly two A-neighbours
  (Y2) 33 c_-^2 > B_Y, B_Y <= sum_j (k_j^2 - 4/9)^2 / (2 (5/9)^2) <= 9 ((4/3) d + d^2)^2 * 81/50
Box near 1/3: kappa_j in [1/3-d, 1/3+d], q_- >= q(1/3-d).
  (Z1) F_Z = k_+/(1+k_+) <= (1/3+d)/(4/3+d) < 3 c_-          => every Z-event has exactly two A-neighbours
  (Z2) 33 c_-^2 > B_Z, B_Z <= sum_j (k_j - 1/3)^2 / (2 (4/3)^2) <= 9 d^2 * 9/32"""
from fractions import Fraction as Fr
def q(k): return k * (1 - k) / 2
def ok23(d):
    qm = q(Fr(2, 3) + d); cm = qm / (1 + qm)
    FY = (Fr(1, 3) + d) / (Fr(5, 3) - d)
    BY = 9 * (Fr(4, 3) * d + d * d) ** 2 * Fr(81, 50)
    return FY < 3 * cm and 33 * cm * cm > BY, float(FY), float(3 * cm), float(33 * cm * cm), float(BY)
def ok13(d):
    qm = q(Fr(1, 3) - d); cm = qm / (1 + qm)
    FZ = (Fr(1, 3) + d) / (Fr(4, 3) + d)
    BZ = 9 * d * d * Fr(9, 32)
    return FZ < 3 * cm and 33 * cm * cm > BZ, float(FZ), float(3 * cm), float(33 * cm * cm), float(BZ)
for name, f in (("near 2/3", ok23), ("near 1/3", ok13)):
    best = None
    for i in range(0, 200):
        d = Fr(i, 1000)
        r = f(d)
        if r[0]: best = (d, r)
        else: break
    print(name, "largest delta (step 1/1000) with both criteria:", best[0], "=", float(best[0]), " data", best[1][1:])
    print("   first failure at", float(Fr(i, 1000)), f(Fr(i, 1000))[1:])

# Extended criteria (entry 11, version with neighbourhoods of <= n events): every Y- (resp. Z-) event then covers
# <= C(n,2) pairs, so >= 45 - 12*C(n,2) pairs are uncovered; n = 3 gives 45 - 36 = 9.
def gen(center, d, n, side):
    if side == "Y":
        qm = q(Fr(2, 3) + d) if center == "2/3" else None
        F = (Fr(1, 3) + d) / (Fr(5, 3) - d)
        B = 9 * (Fr(4, 3) * d + d * d) ** 2 * Fr(81, 50)
    else:
        qm = q(Fr(1, 3) - d)
        F = (Fr(1, 3) + d) / (Fr(4, 3) + d)
        B = 9 * d * d * Fr(9, 32)
    cm = qm / (1 + qm)
    unc = 45 - 12 * n * (n - 1) // 2
    return F < (n + 1) * cm and unc > 0 and unc * cm * cm > B
for side, center in (("Y", "2/3"), ("Z", "1/3")):
    for n in (2, 3):
        best = Fr(0)
        for i in range(0, 400):
            d = Fr(i, 1000)
            if d >= Fr(1, 6): break
            if gen(center, d, n, side): best = d
            else: break
        print("side %s near %s, neighbourhoods <= %d events: excluded for |kappa_j - %s| <= %s" % (side, center, n, center, float(best)))
