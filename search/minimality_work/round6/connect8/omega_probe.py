"""GUIDANCE: smallest omega = nu + kappa^2 for which an event with c_x >= 1/11 is compatible with C1, |f|^2 <= 11 omega, U <= 1 and (RPM) (complex r_a)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); secs=float(sys.argv[2]); mode=sys.argv[3]   # mode: nu0 (nu=0), nuw (nu=omega), free
def solve(n):
    I,J=np.triu_indices(n,1)
    def un(v):
        x=v[:n]; y=v[n:2*n]; f=v[2*n]; w=v[2*n+1]; nu={'nu0':0.0,'nuw':w,'free':v[2*n+2]*w}[mode]; R2=x*x+y*y; ca=1/(9+R2); return x,y,f,w,nu,R2,ca
    def eq(v):
        x,y,f,w,nu,R2,ca=un(v); return np.array([np.sum(ca*(3+x*f))-1,np.sum(ca*y)*f])
    def iq(v):
        x,y,f,w,nu,R2,ca=un(v); re=x[I]*x[J]+y[I]*y[J]; d2=(x[I]-x[J])**2+(y[I]-y[J])**2
        rpm=0.75+(nu-.25)*re+w*d2/4-((3+f*(x[I]+x[J])/2)**2+f*f*(y[I]+y[J])**2/4)/11
        return np.concatenate([rpm,[11*w-f*f,1-np.sum(R2*ca)]])
    v0=np.concatenate([rng.normal(size=2*n)*rng.uniform(.3,3),[rng.uniform(0,1),rng.uniform(.01,.3),rng.uniform()]])
    s=minimize(lambda v:v[2*n+1],v0,constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],bounds=[(-60,60)]*(2*n)+[(0,3),(0,1),(0,1)],method='SLSQP',options={'maxiter':400})
    if np.abs(eq(s.x)).max()<1e-8 and iq(s.x).min()>-1e-8: return s.fun,s.x
    return np.inf,None
t0=time.time(); best={}
while time.time()-t0<secs:
    for n in (3,4,5,6):
        w,v=solve(n)
        if w<best.get(n,(np.inf,))[0]: best[n]=(w,v)
for n in best:
    w,v=best[n]; r=v[:n]+1j*v[n:2*n]; print("mode",mode,"n",n,"min omega %.5f"%w," |r|",np.abs(r).round(3)," arg/deg",np.degrees(np.angle(r)).round(1)," f %.4f"%v[2*n]," u",(np.abs(r)**2/(9+np.abs(r)**2)).round(3))
