"""map of (nu_XY, P_XY) over the shape space of (10,10,x): guidance."""
import numpy as np
rng = np.random.default_rng(0); N = 400000
a = rng.uniform(1e-4, 1/3, N); nu = rng.uniform(1e-4, .9999, N); bB = rng.uniform(1e-3, 1, N)
bC = .375*a/np.sqrt(nu)/bB
nB = .75*a + bB**2; nC = .75*a + bC**2
ok = (1-nu)*(1-a) >= bB**2 + bC**2 + .75*a
gB = bB + 2*bC*np.sqrt(nu); gC = bC + 2*bB*np.sqrt(nu)
print("feasible", ok.sum(), "max gammas", gB[ok].max(), gC[ok].max(), "max sum nu", (nB+nC+nu)[ok].max())
P = np.array([gB**2-nB, gC**2-nC, 4*nB*nC-1.5*a])[:, ok]; V = np.array([nB, nC, nu])[:, ok]
A = a[ok]; NU = nu[ok]; BB = bB[ok]; BC = bC[ok]
# for each shape: smallest P among the pairs with nu_XY <= t
for t in (.25, .4, .5, .6):
    Q = np.where(V <= t, P, 9); m = Q.min(0); i = m.argmax()
    print("t", t, "max over shapes of min P:", m[m < 9].max() if (m<9).any() else None, "no pair:", (m >= 9).mean(),
          "at a,nu,bB,bC", A[i], NU[i], BB[i], BC[i], "nus", V[:, i], "Ps", P[:, i])
    print("   quantiles", np.quantile(m[m < 9], [.1,.25,.5,.75,.9,.99]))
