"""Guidance: max over rank-one tails (constraints (i), (ii) of entry 2) of min over a SUBSET of the tail numbers."""
import numpy as np, sys
rng = np.random.default_rng(5); N = 3000000
a = rng.uniform(0, 1/3, N); nu = rng.uniform(0, 1, N); beta = rng.uniform(0, 1, N); nC = rng.uniform(0, 1, N)
tau = 3*a/(8*beta)
ok = (tau**2 <= nu*(nC - 0.75*a)) & ((beta+tau)**2 <= (1-nu)*(1-nC-a/4))
a, nu, beta, nC, tau = a[ok], nu[ok], beta[ok], nC[ok], tau[ok]
nB = 0.75*a + beta**2
tAB = np.sqrt((nB-.25)**2+.75*a); tAC = np.sqrt((nC-.25)**2+.75*a); tBC = np.abs(nu-.25)
print("feasible", ok.sum())
for name, m in [("AB,AC", np.minimum(tAB, tAC)), ("AB,BC", np.minimum(tAB, tBC)), ("AC,BC", np.minimum(tAC, tBC)),
                ("all", np.minimum(np.minimum(tAB, tAC), tBC))]:
    i = np.argmax(m); print("%-6s max min = %.4f  at a=%.3f nu=%.3f nu_B=%.3f nu_C=%.3f" % (name, m[i], a[i], nu[i], nB[i], nC[i]))
