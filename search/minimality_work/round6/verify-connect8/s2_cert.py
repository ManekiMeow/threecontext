"""Referee session 2: attack on the numerical certificates of C8-CERT (real pairs with (PM)).  For the reported (p1,p2,p3) minimise
p1 A + p2 B + p3 C over admissible events with an independent parametrisation (signed r_i through angles, f; 'c' from (a_x,b_x)), n = 2..9, many starts.
Admissible: C1, (PM) for all pairs, 3+r_i f >= 0, U <= 1, sum frame bound, c <= 1/9.  A minimum clearly below 3 kills the certificate at that point."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); secs=float(sys.argv[2])
pts=[(.2,None,.2,(.3697,1.7457,.7341)),(.15,None,.05,(.0055,2.2783,2.9754)),(.02,None,.02,(1.087,1.3407,12.6957)),(.2,None,.1,(.3761,1.3982,-.3411)),(.03,None,.01,(1.1364,1.1799,13.0909)),(.1,None,.02,(.0194,2.1671,7.6019))]
def geom(th,f,nu,k2):
    r=3*np.tan(th); ca=np.cos(th)**2/9; al=3*(ca*r).sum()+f*(ca*r*r).sum(); be=f-al; return r,ca,al,be
for nu,_,nB,p in pts:
    k2=4*nB*(1-nu-nB)/(1-nu); best={}; t0=time.time(); runs=0
    while time.time()-t0<secs:
        n=int(rng.integers(2,10)); I,J=np.triu_indices(n,1)
        def obj(v): r,ca,al,be=geom(v[:n],v[n],nu,k2); return p[0]*al*al/nu+p[1]*be*be/k2+p[2]*al*be
        def eq(v): r,ca,al,be=geom(v[:n],v[n],nu,k2); return np.array([(ca*(3+r*v[n])).sum()-1])
        def iq(v):
            r,ca,al,be=geom(v[:n],v[n],nu,k2); f=v[n]; ic=9+al*al/nu+be*be/k2+4*al*be; U=(ca*r*r).sum(); sg=(ca*r).sum()
            return np.concatenate([(.75+(nu-.25)*r[I]*r[J])*ic-(3+r[I]*f)*(3+r[J]*f),3+r*f,[1-U,(9-n+U)*(1-U)-9*sg*sg,ic-9]])
        k=rng.integers(1,n+1); v0=np.concatenate([np.repeat(rng.uniform(-1.5,1.5,2),[k,n-k])+rng.normal(0,.15,n)*rng.integers(0,2),[rng.exponential(1.2)]]); v0[:n]=np.clip(v0[:n],-1.5,1.5)
        try: s=minimize(obj,v0,constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],bounds=[(-1.55,1.55)]*n+[(0,30)],method='SLSQP',options={'maxiter':250})
        except Exception: continue
        runs+=1
        if abs(eq(s.x))[0]<1e-8 and iq(s.x).min()>-1e-8 and s.fun<best.get(n,(9,))[0]: best[n]=(s.fun,s.x)
    m=min(best,key=lambda n:best[n][0]); r,ca,al,be=geom(best[m][1][:m],best[m][1][m],nu,k2); ic=9+al*al/nu+be*be/k2+4*al*be
    print("nu=%.2f nu'=%.2f p1+p2=%.3f runs %d: min over n: %s ; overall %.4f at n=%d r=%s f=%.3f c=%.5f"%(nu,nB,p[0]+p[1],runs,{n:round(float(best[n][0]),4) for n in sorted(best)},best[m][0],m,np.sort(r).round(3),best[m][1][m],1/ic),flush=True)
