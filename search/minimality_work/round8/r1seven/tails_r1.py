"""Guidance only: the rank-one seven-plane tail of (10,10,10) is the explicit family
(a, beta, betaC, nu) with beta*betaC*sqrt(nu) = 3a/8 and Gram (1-nu)(1-a) - beta^2 - betaC^2 - 3a/4 >= 0
(Prop 3.97(d)).  Tail numbers: th_AB = sqrt((nu_B-1/4)^2 + 3a/4), th_AC likewise, th_BC = |nu - 1/4|."""
import numpy as np
rng = np.random.default_rng(1)
best = (-1, None); N = 400000
a = rng.uniform(0, 1/3, N); nu = rng.uniform(0, 1, N); beta = rng.uniform(0, 1, N)
bC = 3*a/(8*beta*np.sqrt(nu))
gram = (1-nu)*(1-a) - beta**2 - bC**2 - 0.75*a
ok = gram >= 0
a, nu, beta, bC = a[ok], nu[ok], beta[ok], bC[ok]
nB = 0.75*a + beta**2; nC = 0.75*a + bC**2
tAB = np.sqrt((nB-0.25)**2 + 0.75*a); tAC = np.sqrt((nC-0.25)**2 + 0.75*a); tBC = np.abs(nu-0.25)
mn = np.minimum(np.minimum(tAB, tAC), tBC)
i = np.argmax(mn)
print("feasible samples", ok.sum())
print("max min(th) = %.4f at a=%.4f nu=%.4f beta=%.4f betaC=%.4f  (th_AB, th_AC, th_BC) = (%.4f, %.4f, %.4f)" % (
      mn[i], a[i], nu[i], beta[i], bC[i], tAB[i], tAC[i], tBC[i]))
print("max th_AB %.4f, max th_AC %.4f, max th_BC %.4f" % (tAB.max(), tAC.max(), tBC.max()))
print("max sum %.4f" % (tAB+tAC+tBC).max())
# max of min(th_AB, th_AC) (pairs with base A)
m2 = np.minimum(tAB, tAC); j = np.argmax(m2)
print("max min(th_AB,th_AC) = %.4f at a=%.4f nu=%.4f, th_BC=%.4f" % (m2[j], a[j], nu[j], tBC[j]))
DAB = 0.75*a + 4*(3*a/(8*beta))**2; DAC = 0.75*a + 4*beta**2*nu; DBC = 4*nB*nC - 1.5*a
print("Delta_AB range [%.4f, %.4f]; Delta_AC [%.4f, %.4f]; Delta_BC [%.4f, %.4f]" % (DAB.min(), DAB.max(), DAC.min(), DAC.max(), DBC.min(), DBC.max()))
gam = beta + 2*3*a/(8*beta)
print("gamma range [%.4f, %.4f]" % (gam.min(), gam.max()))
