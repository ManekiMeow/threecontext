"""GUIDANCE: maximise c_z over event types under the pair-mass bound (PM), real positive case.
type: n neighbours with r_i real, f >= 0 (sign gauge), c_i = 1/(9+r_i^2), w_i = c_i(3+r_i f) > 0, sum w_i = 1.
c_z <= min over pairs (3/4+(nu-1/4) r_i r_j)/((3+r_i f)(3+r_j f)).   alpha = sum w_i r_i, beta = f - alpha."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def cmax(r,f,nu):
    n=len(r); m=np.inf
    for i in range(n):
        for j in range(i+1,n):
            m=min(m,(0.75+(nu-.25)*r[i]*r[j])/((3+r[i]*f)*(3+r[j]*f)))
    return m
def best(n,nu,tries=40):
    b=(-1,)
    for _ in range(tries):
        x0=np.concatenate([rng.normal(size=n)*rng.uniform(.2,4),[rng.uniform(0,3)],[0.08]])
        cons=[{'type':'eq','fun':lambda x:np.sum((3+x[:n]*x[n])/(9+x[:n]**2))-1},
              {'type':'ineq','fun':lambda x:3+x[:n]*x[n]-1e-6},
              {'type':'ineq','fun':lambda x:np.array([0.75+(nu-.25)*x[i]*x[j]-x[n+1]*(3+x[i]*x[n])*(3+x[j]*x[n]) for i in range(n) for j in range(i+1,n)])},
              {'type':'ineq','fun':lambda x:1-np.sum(x[:n]**2/(9+x[:n]**2))}]   # U <= 1
        s=minimize(lambda x:-x[n+1],x0,constraints=cons,bounds=[(-30,30)]*n+[(0,30),(0,1/9)],method='SLSQP',options={'maxiter':300})
        if s.success and abs(cons[0]['fun'](s.x))<1e-8 and min(cons[2]['fun'](s.x))>-1e-8 and s.x[n+1]>b[0]:
            r=s.x[:n]; f=s.x[n]; w=(3+r*f)/(9+r**2); al=np.sum(w*r)
            b=(s.x[n+1],np.sort(r).round(3),round(f,4),round(al,4),round(f-al,4),round(np.sum(r**2/(9+r**2)),4))
    return b
for nu in (0.0,0.1,0.2,0.25,0.3,0.4,0.5):
    for n in (3,4,5):
        b=best(n,nu); print("nu %.2f n %d  max c = %.5f (12c = %.4f)  r %s f %s alpha %s beta %s U %s"%((nu,n,b[0],12*b[0])+tuple(b[1:])) if len(b)>1 else (nu,n,'none'))
