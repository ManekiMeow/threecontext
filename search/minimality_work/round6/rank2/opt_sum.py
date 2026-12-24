"""Guidance only: maximise D_AB + D_BC + D_CA (tail trace norms) under tr(P_A P_B P_C) = -1/8. usage: n k cplx seed reps"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
n,k,cplx,seed,reps=[int(v) for v in sys.argv[1:6]]; lo=float(sys.argv[6]) if len(sys.argv)>6 else None
dims=dict(A=2,B=2,C=k); rng=np.random.default_rng(seed)
def unpack(v):
    out={}; i=0
    for nm in 'ABC':
        m=n*dims[nm]; X=v[i:i+m].reshape(n,dims[nm]); i+=m
        if cplx: X=X+1j*v[i:i+m].reshape(n,dims[nm]); i+=m
        out[nm]=np.linalg.qr(X)[0]
    return out
def D(P,Q): return np.abs(np.linalg.svd(P.conj().T@Q,compute_uv=False)[:2]**2-.25).sum()
def trip(v):
    q=unpack(v); t=np.trace((q['A'].conj().T@q['B'])@(q['B'].conj().T@q['C'])@(q['C'].conj().T@q['A'])); return [t.real+1/8,t.imag]
def Ds(v):
    q=unpack(v); return np.array([D(q['A'],q['B']),D(q['B'],q['C']),D(q['C'],q['A'])])
nv=sum(n*d for d in dims.values())*(2 if cplx else 1); best=None
for rep in range(reps):
    x0=rng.normal(size=nv); cons=[{'type':'eq','fun':lambda x:np.array(trip(x)[:(2 if cplx else 1)])}]
    if lo is not None: cons+= [{'type':'ineq','fun':(lambda x,j=j:Ds(x)[j]-lo)} for j in range(3)]
    r=minimize(lambda x:-Ds(x).sum(),x0,constraints=cons,method='SLSQP',options={'maxiter':300,'ftol':1e-11})
    if max(abs(t) for t in trip(r.x))<1e-7:
        d=Ds(r.x)
        if best is None or d.sum()>best[0]: best=(d.sum(),d)
print("n=%d k=%d cplx=%d lo=%s max sum = %.5f D(AB,BC,CA)=%s"%(n,k,cplx,lo,best[0],np.round(best[1],4)))
