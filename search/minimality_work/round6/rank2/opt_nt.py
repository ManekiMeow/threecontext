"""Guidance only (local optimisation): r = 2 on A with n_t = 7 - e common trine planes, e = 0,1,2.
R = N_1 + .. + N_e + R1, N_i = span(m_i, phat_i); B_R = <b_N1..b_Ne> + B_1, C_R = <c_N..> + C_1 with B_1 (dim 2), C_1 (dim k) in R1;
A_R = <m_1..m_e> + L, L (dim 2) in span(phat_i) + R1.  Constraint: tr(P_L P_B P_C) = -1/8 (Lemma 3.74(d), r = 2).
Then E m_i = 0 and E has rank <= 2 on A.  Maximise min(D_AB, D_AC, D_BC), D = sum over all cosines of |k^2 - 1/4|."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
e,n1,k,seed,reps=[int(v) for v in sys.argv[1:6]]; which=sys.argv[6].split(',') if len(sys.argv)>6 else ['AB','AC','BC']
rng=np.random.default_rng(seed); n=2*e+n1; I=np.eye(n); m=I[:,:e]; ph=I[:,e:2*e]; R1=I[:,2*e:]; r3=np.sqrt(3)/2
bN=m/2+r3*ph; cN=m/2-r3*ph; Lsp=np.hstack([ph,R1])
def unp(v):
    i=0; X=v[i:i+(e+n1)*2].reshape(e+n1,2); i+=(e+n1)*2; Y=v[i:i+n1*2].reshape(n1,2); i+=n1*2; Z=v[i:i+n1*k].reshape(n1,k)
    L=Lsp@np.linalg.qr(X)[0]; return np.hstack([m,L]),np.hstack([bN,R1@np.linalg.qr(Y)[0]]),np.hstack([cN,R1@np.linalg.qr(Z)[0]]),L
def D(P,Q,d):
    s=np.linalg.svd(P.T@Q,compute_uv=False); s=np.concatenate([s,np.zeros(max(0,d-len(s)))])[:d]; return np.abs(s**2-.25).sum()
def Ds(v):
    A,B,C,L=unp(v); return dict(AB=D(A,B,e+2),AC=D(A,C,e+2),BC=D(B,C,e+2))
def tr(v): A,B,C,L=unp(v); return np.trace(L.T@B@(B.T@C)@(C.T@L))+1/8
nv=(e+n1)*2+n1*2+n1*k; best=None
for _ in range(reps):
    x0=np.concatenate([rng.normal(size=nv),[.3]])
    cons=[{'type':'eq','fun':lambda x:tr(x[:-1])}]+[{'type':'ineq','fun':(lambda x,w=w:Ds(x[:-1])[w]-x[-1])} for w in which]
    r=minimize(lambda x:-x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':250,'ftol':1e-10}); d=Ds(r.x[:-1])
    if abs(tr(r.x[:-1]))<1e-7:
        val=min(d[w] for w in which)
        if best is None or val>best[0]: best=(val,{a:round(float(b),4) for a,b in d.items()},np.round(np.linalg.norm(unp(r.x[:-1])[3][e:2*e],axis=1)**2,3))
print("n_t=%d n1=%d k=%d pairs=%s max-min=%.4f D=%s |P_L phat|^2=%s"%(7-e,n1,k,which,*best))
