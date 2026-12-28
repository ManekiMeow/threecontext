"""Exploration: the four-square proof for three events with three neighbours (six-cycle), for a fourth row with K >= 1 contacts at once.
0 <= K7(a) + g (e+t6-3) + m sum_j |V_j - alpha psi - beta X - eps_j delta f_6|^2 + n |psi - x X - y f_6 - z sum_j A_j|^2 ,  m delta = n y z
   = const + ce e + cv v + ct t6 + cc c ;  ct is largest for K=1."""
import numpy as np
from scipy.optimize import minimize
kap=lambda m,a:min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def coef(p,K=1,E=3):
    a,g,m,al,be,n,x,y,z=p; k=kap(7,a); de=n*y*z/m
    return (9*a*a-36*a+18-9*k-E*g+27*m*al*al+9*n,(6*a-3)+g+m*(-2*be+6*al*be+3*be*be)+n*(x*x-2*x-2*x*z),(5-2*a+k)+m*(1-6*al)+n*(z*z-2*z),g+m*(2*al*de*(3-2*K)+3*de*de)+n*(y*y-2*y),-4-4*m*be+4*n*x*z)
if __name__=='__main__':
    best=None; rng=np.random.default_rng(0)
    for tr in range(200):
        p0=np.array([1.65,.25,8.,.2,.3,1.,1.9,.3,1.85])*(1+.15*rng.normal(size=9))
        r=minimize(lambda p:coef(p)[0],p0,method='SLSQP',constraints=[dict(type='eq',fun=lambda p,i=i:coef(p)[i]) for i in (1,2,3,4)],bounds=[(1.4,1.9),(0,5),(.5,50),(0,1),(0,1),(.05,20),(0,5),(0,3),(0,5)],options=dict(maxiter=500,ftol=1e-13))
        if r.success and (best is None or r.fun<best.fun): best=r
    print('minimum of the constant',best.fun); print(dict(zip('a g m alpha beta n x y z'.split(),np.round(best.x,5)))); print([coef(best.x,K) for K in (1,2,3)])
