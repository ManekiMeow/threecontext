"""GUIDANCE: maximise c_z under (PM) AND the exact normalisation 1/c = 9 + alpha^2/nu + beta^2/kappa^2 + 4 alpha beta (EP-TAIL).
If max c_z < 1/11 for all n, nu, kappa: contradiction with sum_z c_z = 1 over 11 events (real positive case)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, time
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 3)
def best(n,nu,k2,tries=25,pm=True):
    b=(-1,)
    def quant(x):
        r=x[:n]; f=x[n]; w=(3+r*f)/(9+r**2); al=np.sum(w*r); be=f-al
        return w,al,be,9+al*al/nu+be*be/k2+4*al*be
    I,J=np.triu_indices(n,1)
    for _ in range(tries):
        x0=np.concatenate([rng.normal(size=n)*rng.uniform(.2,3),[rng.uniform(0,2)],[0.08]])
        cons=[{'type':'eq','fun':lambda x:np.sum(quant(x)[0])-1},
              {'type':'eq','fun':lambda x:x[n+1]*quant(x)[3]-1},
              {'type':'ineq','fun':lambda x:3+x[:n]*x[n]-1e-7},
              {'type':'ineq','fun':lambda x:1-np.sum(x[:n]**2/(9+x[:n]**2))}]
        if pm: cons.append({'type':'ineq','fun':lambda x:0.75+(nu-.25)*x[I]*x[J]-x[n+1]*(3+x[I]*x[n])*(3+x[J]*x[n])})
        s=minimize(lambda x:-x[n+1],x0,constraints=cons,bounds=[(-30,30)]*n+[(0,30),(0,1/9)],method='SLSQP',options={'maxiter':250})
        if s.success and all(abs(c['fun'](s.x)).max()<1e-7 if c['type']=='eq' else np.min(c['fun'](s.x))>-1e-7 for c in cons) and s.x[n+1]>b[0]:
            w,al,be,_=quant(s.x); r=s.x[:n]
            b=(s.x[n+1],np.sort(r).round(3),round(s.x[n],4),round(al,4),round(be,4),round(np.sum(r**2/(9+r**2)),3))
    return b
if __name__=="__main__":
    t0=time.time()
    for nu in (0.02,0.1,0.2,0.3,0.4,0.5,0.6,0.8):
        for fr in (1.0,0.5):
            k2=fr*(1-nu); out=[]
            for n in (2,3,4,5,6):
                b=best(n,nu,k2,tries=14); out.append("n%d: %.4f"%(n,11*b[0]) if len(b)>1 else "n%d: none"%n)
                if n==4: b4=b
            print("nu %.2f k2 %.3f  11*max c:  %s   | n=4 at %s"%(nu,k2,"  ".join(out),b4[1:]),flush=True)
            if time.time()-t0>100: sys.exit()
