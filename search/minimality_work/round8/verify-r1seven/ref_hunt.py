"""Counterexample hunt on random REAL tail geometries for x = 10, 11, 12 (R' = R^k, l_perp = L u, b', C_1 of dim x - 9,
alpha fixed by the triple constraint <u|b'><b'|P_C1|u> L^2 = -(3/8) alpha^2): necessary conditions (i), (ii), (iii),
nu_B <= beta, and the proved tail bounds R1-TAIL-AN (a)-(c), R1-TAIL-BB (d)-(f)."""
import numpy as np
rng = np.random.default_rng(77)
cnt = 0; bad = {}
mx = dict(thAB=0, thAC=0, minABAC=0, minABBC=0, minACBC10=0, sum10=0, thAB_nu777=0, sum_all=0)
def flag(k): bad[k] = bad.get(k, 0) + 1
for trial in range(300000):
    x = (10, 11, 12)[trial % 3]; k = x - 7 + rng.integers(0, 2)          # dim of R' - N
    u = rng.normal(size=k); u /= np.linalg.norm(u)
    bp = rng.normal(size=k); bp /= np.linalg.norm(bp)
    if rng.random() < 0.5:   # bias b' towards u to get larger beta
        bp = bp + rng.uniform(0, 3) * u; bp /= np.linalg.norm(bp)
    C = np.linalg.qr(rng.normal(size=(k, x - 9)))[0]; PC1 = C @ C.T
    T = (u @ bp) * (bp @ PC1 @ u)
    if (u @ bp) < 0: bp = -bp
    if T >= -1e-9: continue
    L2 = (3 / 8) / (3 / 8 - T); a = 1 - L2; lp = np.sqrt(L2) * u
    beta = lp @ bp; tau = -(bp @ PC1 @ lp); nu = bp @ PC1 @ bp
    nB = 0.75 * a + beta ** 2; nC = 0.75 * a + lp @ PC1 @ lp
    cnt += 1
    if abs(tau - 3 * a / (8 * beta)) > 1e-9: flag('tau')
    if tau ** 2 > nu * (nC - 0.75 * a) + 1e-12: flag('(i)')
    if (beta + tau) ** 2 > (1 - nu) * (1 - nC - a / 4) + 1e-12: flag('(ii)')
    if nB + nC > 1 + 1e-12: flag('(iii)')
    if a > 1 / 3 + 1e-12: flag('a<=1/3')
    if nB > beta + 1e-12: flag('nuB<=beta')
    th = lambda n: np.sqrt((n - 0.25) ** 2 + 0.75 * a)
    tAB, tAC, tBC = th(nB), th(nC), abs(nu - 0.25)
    mx['thAB'] = max(mx['thAB'], tAB); mx['thAC'] = max(mx['thAC'], tAC)
    mx['minABAC'] = max(mx['minABAC'], min(tAB, tAC)); mx['minABBC'] = max(mx['minABBC'], min(tAB, tBC))
    mx['sum_all'] = max(mx['sum_all'], tAB + tAC + tBC)
    if x == 10: mx['minACBC10'] = max(mx['minACBC10'], min(tAC, tBC)); mx['sum10'] = max(mx['sum10'], tAB + tAC + tBC)
    if nu >= 0.777: mx['thAB_nu777'] = max(mx['thAB_nu777'], tAB)
print("geometries", cnt, "violations of necessary conditions:", bad if bad else "none")
print({k: round(v, 4) for k, v in mx.items()})
print("bounds: thAB, thAC < 0.75; min(AB,AC) <= 0.559; min(AB,BC) < 0.371; x=10 min(AC,BC) < 0.371; x=10 sum < 1.26; nu>=0.777 => thAB < 1/3")
