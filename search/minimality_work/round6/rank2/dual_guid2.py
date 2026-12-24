import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from dual_bound import ub
from scipy.optimize import minimize
MUS=np.concatenate([np.linspace(0,4,33),np.geomspace(4.3,80,28)])
def g(k8,k9,tA,tB,ph,refA,refB):
    k8=np.asarray(k8,float); vals=np.stack([ub(k8,k9,tA,tB,ph,m*np.ones_like(k8),refA,refB) for m in MUS],0)
    return vals.min(0)
rng=np.random.default_rng(3)
def sample(N):
    out=[]
    while sum(len(o) for o in out)<N:
        k8=rng.uniform(0,1,4*N); k9=rng.uniform(.7,1,4*N); D=np.abs(k8**2-.25)+np.abs(k9**2-.25)
        ok=(k8<=k9)&(D>=7/12)&((k8-.5)**2+(k9-.5)**2<=.25); out.append(np.column_stack([k8,k9])[ok])
    return np.concatenate(out)[:N]
for refA,refB in ((True,True),(False,True),(False,False)):
    N=3000; k=sample(N); tA,tB,ph=rng.uniform(0,np.pi,N),rng.uniform(0,np.pi,N),rng.uniform(0,np.pi,N)
    v=g(k[:,0],k[:,1],tA,tB,ph,refA,refB); top=np.argsort(-v)[:8]; best=(-1,None)
    for i in top:
        def f(x):
            k8,k9=x[0],x[1]
            if not(0<=k8<=1 and 0<=k9<=1): return 10
            D=abs(k8*k8-.25)+abs(k9*k9-.25); pen=50*max(0,7/12-D)+50*max(0,(k8-.5)**2+(k9-.5)**2-.25)
            return -g(np.array([k8]),np.array([k9]),np.array([x[2]]),np.array([x[3]]),np.array([x[4]]),refA,refB)[0]+pen
        r=minimize(f,[k[i,0],k[i,1],tA[i],tB[i],ph[i]],method='Nelder-Mead',options={'maxiter':220,'xatol':1e-4,'fatol':1e-6})
        if -r.fun>best[0]: best=(-r.fun,np.round(r.x,3))
    print("refl A/B",refA,refB," random max %.4f refined %.4f at %s ; target 7/6=%.4f"%(v.max(),best[0],best[1],7/6))
