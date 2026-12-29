# Explore: max over (nuY, nuZ) of min(theta_ex(nuY, chiY_max), theta_ex(nuZ, chiZ_max))
# theta_ex(nu, chi) = top root of lam^2 (1 - 4 nu chi^2) - lam chi^2 (1 - 2 nu) - nu chi^2/4 = 0
import numpy as np
def theta_ex(nu, chi):
    a = 1 - 4*nu*chi**2; b = -chi**2*(1-2*nu); c = -nu*chi**2/4
    if a <= 1e-14: return np.inf
    disc = b*b - 4*a*c
    return (-b + np.sqrt(disc))/(2*a)
def theta_star(nu, chi):
    s = np.sqrt(nu)
    if chi <= 0.5: return chi*(s/2+chi)/(1+2*s*chi)
    if 2*s*chi >= 1: return np.inf
    return 0.25 + (chi**2-0.25)/(1-2*s*chi)
best = (-1, None); bests=(-1,None)
N = 400
for i in range(1, N):
    for j in range(1, N):
        nY = i/N; nZ = j/N
        if nY + nZ > 1: continue
        sl = 1 - nY - nZ
        cY2 = 4*nZ*sl/(1-nY); cZ2 = 4*nY*sl/(1-nZ)
        cY2 = min(cY2, 1-nY); cZ2 = min(cZ2, 1-nZ)
        tY = theta_ex(nY, np.sqrt(cY2)); tZ = theta_ex(nZ, np.sqrt(cZ2))
        m = min(tY, tZ)
        if m > best[0]: best = (m, (nY, nZ, cY2, cZ2, tY, tZ))
        sY = theta_star(nY, np.sqrt(cY2)); sZ = theta_star(nZ, np.sqrt(cZ2))
        ms = min(sY, sZ)
        if ms > bests[0]: bests = (ms, (nY, nZ, cY2, cZ2, sY, sZ))
print("max min theta_ex:", best)
print("max min theta_star:", bests)
# monotonicity of theta_ex in chi (spot check)
viol = 0
for nu in np.linspace(0.01, 0.99, 50):
    prev = -1
    for chi in np.linspace(0.001, np.sqrt(1-nu), 200):
        t = theta_ex(nu, chi)
        if t < prev - 1e-12: viol += 1
        prev = t
print("monotonicity violations in chi:", viol)
