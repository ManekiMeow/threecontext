"""GUIDANCE ONLY (local optimisation, no proof).  Tail problem for rank r on a 10-event context with n_t = 9 - r common trine
planes (all of U = ker E cap A' trine): A_R = L (dim r), B_R (dim 9 - n_t = r for |B| = 10), C_R (dim x - 1 - n_t), in R1 (dim n1);
constraint tr(P_L P_B P_C) = (1 - r)/8 (Lemma 3.74(d)).  Maximise min(D_AB, D_AC, D_BC), D = sum over cosines |k^2 - 1/4|.
usage: opt_r3.py r dimC n1 seed reps"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
r,kc,n1,seed,reps=[int(v) for v in sys.argv[1:6]]
rng=np.random.default_rng(seed)
def unp(v):
    i=0; X=v[i:i+n1*r].reshape(n1,r); i+=n1*r; Y=v[i:i+n1*r].reshape(n1,r); i+=n1*r; Z=v[i:i+n1*kc].reshape(n1,kc)
    return np.linalg.qr(X)[0],np.linalg.qr(Y)[0],np.linalg.qr(Z)[0]
def D(P,Q,d):
    s=np.linalg.svd(P.T@Q,compute_uv=False); s=np.concatenate([s,np.zeros(max(0,d-len(s)))])[:d]; return np.abs(s**2-.25).sum()
def Ds(v):
    A,B,C=unp(v); return np.array([D(A,B,r),D(A,C,r),D(B,C,r)])
def tr(v): A,B,C=unp(v); return np.trace(A.T@B@(B.T@C)@(C.T@A))-(1-r)/8
nv=n1*(2*r+kc); best=None
for _ in range(reps):
    x0=np.concatenate([rng.normal(size=nv),[.3]])
    cons=[{'type':'eq','fun':lambda x:tr(x[:-1])}]+[{'type':'ineq','fun':(lambda x,w=w:Ds(x[:-1])[w]-x[-1])} for w in range(3)]
    res=minimize(lambda x:-x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':300,'ftol':1e-10})
    if abs(tr(res.x[:-1]))<1e-7:
        d=Ds(res.x[:-1]); val=d.min()
        if best is None or val>best[0]: best=(val,np.round(d,4))
print("r=%d dimC=%d n1=%d: max-min=%.4f D=%s"%(r,kc,n1,*best))
