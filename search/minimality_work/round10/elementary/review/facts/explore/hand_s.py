"""Exploration: the four-square scheme for s events with s neighbours, M = 10-s, a further row with K>=1 contacts.
 0 <= K_M(a) + g (e+t6-s) + m sum_j |V_j - al psi - be X - eps_j de f6|^2 + n |psi - x X - y f6 - z A|^2,  A=(2P-1)Y, m de = n y z, m be = n x z - 1.
Upper bound over s-1<=e<=v<=s, 0<=t6<=1 must be negative."""
import numpy as np, sys
from scipy.optimize import minimize
def kap(m,a): return min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def coef(p,s,K=1):
    a,al,be,n,x,y,z=p[:7]; M=10-s; k=kap(M,a); m=(n*x*z-1)/be; de=n*y*z/m
    return (9*a*a-36*a-45+9*M-9*k+9*s*m*al*al+9*n, 6*a-M+4+m*(-2*be+2*s*al*be+s*be*be)+n*(x*x-2*x-2*x*z), 5-2*a+k+m*(1-6*al)+n*(z*z-2*z), m*(2*al*de*(s-2*K)+s*de*de)+n*(y*y-2*y), m, de)
def worst(p,s,K=1):
    c0,ce,cv,ct,m,de=coef(p,s,K)
    if not m>0: return 1e3-m
    # for every vertex (e,v): best multiplier g>=0 is common; the function max(ct+g,0)-s g + g e  -> evaluate at the best g by scanning candidates
    vert=((s-1,s-1),(s-1,s),(s,s)); cand=[0.,max(-ct,0.)]
    return min(max(c0+ce*e+cv*v+max(ct+g,0)+g*(e-s) for e,v in vert) for g in cand)
if __name__=='__main__':
    rng=np.random.default_rng(1)
    for s in (2,3,4,5):
        best=None
        for tr in range(60):
            p0=np.array([1.65,.2,.3,1.,1.9,.3,1.85])*(1+.3*rng.normal(size=7))
            r=minimize(worst,p0,args=(s,),method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-9,fatol=1e-11,adaptive=True))
            if best is None or r.fun<best.fun: best=r
        print('s',s,'upper bound',round(best.fun,5),dict(zip('a al be n x y z'.split(),np.round(best.x,4))),'coef',np.round(coef(best.x,s),4),flush=True)
