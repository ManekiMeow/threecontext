"""heuristic: which shapes have a pair with P + 1.2*unc < thr ?  (guidance)"""
import numpy as np
rng = np.random.default_rng(1); N = 1500000
a = rng.uniform(1e-4, 1/3, N); nu = rng.uniform(1e-4, .9999, N); bB = rng.uniform(1e-3, 1, N)
bC = .375*a/np.sqrt(nu)/bB; nB = .75*a + bB**2; nC = .75*a + bC**2
gB = bB + 2*bC*np.sqrt(nu); gC = bC + 2*bB*np.sqrt(nu)
ok = ((1-nu)*(1-a) >= bB**2 + bC**2 + .75*a) & (gB <= 1) & (gC <= 1)
a,nu,bB,bC,nB,nC,gB,gC = [v[ok] for v in (a,nu,bB,bC,nB,nC,gB,gC)]
def eig2(nX): # eigenvalues of [[nX-1/4, s],[s,0]], s = sqrt3/4 alpha
    t = nX-.25; r = np.sqrt(t*t/4 + 3*a/16); return t/2+r, t/2-r
P = np.array([gB**2-nB, gC**2-nC, 4*nB*nC-1.5*a])
unc1 = (4*nu-1)**2/18
def unc2(nX, f):
    p, m = eig2(nX); return (8/9)*f*(p**2+m**2)
for fac in (1.0, 2.0):
    U = np.array([unc2(nB, fac), unc2(nC, fac), unc1])
    S = P + 1.2*U; m = S.min(0)
    for thr in (.068, .1, .15):
        bad = m > thr
        print("fac", fac, "thr", thr, "bad fraction", bad.mean(), "max", m.max(), "at", [round(float(v[m.argmax()]),3) for v in (a,nu,bB,bC,nB,nC)])
    bad = m > .068
    print("   bad region ranges: a", a[bad].min(), a[bad].max(), "nu", nu[bad].min(), nu[bad].max(), "nB", nB[bad].min(), nB[bad].max(), "nC", nC[bad].min(), nC[bad].max())
    print("   BC score in the bad region: quantiles", np.quantile(S[2][bad], [0,.25,.5,.75,1]))
