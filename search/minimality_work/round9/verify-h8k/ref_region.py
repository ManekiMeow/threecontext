"""Referee: independent Monte Carlo / grid check of K2-OPEN-REGION bounds and of NUM-THETA-REGION (guidance only).
Open k=2 region: (nuY, nuZ) with nuY + nuZ < 1 such that for both X the largest admissible chi_X^2,
m_X = 4 nu_X'(1 - nuY - nuZ)/(1 - nu_X) (3.101(g); it is <= 1 - nu_X), satisfies m_X (6 + nu_X) >= 1."""
import numpy as np
rng = np.random.default_rng(12345)
N = 4_000_000
nY = rng.random(N); nZ = rng.random(N); keep = nY + nZ < 1; nY, nZ = nY[keep], nZ[keep]
mY = 4 * nZ * (1 - nY - nZ) / (1 - nY); mZ = 4 * nY * (1 - nY - nZ) / (1 - nZ)
assert (mY <= 1 - nY + 1e-12).all() and (mZ <= 1 - nZ + 1e-12).all()
op = (mY * (6 + nY) >= 1) & (mZ * (6 + nZ) >= 1)
print("MC samples in triangle", keep.sum(), " open fraction %.4f" % op.mean())
print("min nu on open region %.5f (proved bound %.5f)" % (min(nY[op].min(), nZ[op].min()), (1 - np.sqrt(6 / 7)) / 2))
print("max nu on open region %.5f (proved bound %.5f)" % (max(nY[op].max(), nZ[op].max()), (1 + np.sqrt(6 / 7)) / 2))
print("max nuY+nuZ on open region %.5f (proved bound 27/28 = %.5f)" % ((nY + nZ)[op].max(), 27 / 28))
print("min sqrt(m_X) on open region %.5f (proved chi_X >= (3-sqrt5)/2 = %.5f)" % (np.sqrt(np.minimum(mY, mZ)[op]).min(), (3 - np.sqrt(5)) / 2))
# NUM-THETA-REGION: max over (nuY,nuZ) of min(theta_ex,Y, theta_ex,Z), chi^2 at its max (theta_ex increasing in chi)
def thex(nu, c2):
    a = 1 - 4 * nu * c2; b = c2 * (1 - 2 * nu)
    return np.where(a > 0, (b + np.sqrt(b * b + nu * c2 * a)) / (2 * np.where(a > 0, a, 1)), np.inf)
tY = thex(nY, mY); tZ = thex(nZ, mZ); mm = np.minimum(tY, tZ); i = np.argmax(np.where(np.isfinite(mm), mm, -1))
print("max min(theta_ex,Y, theta_ex,Z) = %.5f at nuY=%.4f nuZ=%.4f chiY^2=%.4f chiZ^2=%.4f" % (mm[i], nY[i], nZ[i], mY[i], mZ[i]))
# monotonicity of theta_ex in chi^2 at fixed nu (sampled)
nu = rng.random(200000) * 0.999; c2a = rng.random(200000) * (1 - nu); c2b = c2a + 1e-6 * (1 - nu)
ok = (1 - 4 * nu * c2b > 1e-9)
print("theta_ex increasing in chi^2: violations", int((thex(nu[ok], c2b[ok]) < thex(nu[ok], c2a[ok]) - 1e-12).sum()), "of", int(ok.sum()))
