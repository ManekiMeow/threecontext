"""GUIDANCE ONLY (local optimisation, no proof).  As round6/rank2/opt_nt.py (real models; r = 2, n_t = 7 - e), but with the tilt
eps = sum_k ||P_L phat_k||^2 fixed: maximise min(D_AB, D_AC, D_BC) subject to tr(P_L P_B P_C) = -1/8 and eps = eps0.
usage: opt_eps.py e n1 k eps0 seed reps"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
e,n1,k=[int(v) for v in sys.argv[1:4]]; eps0=float(sys.argv[4]); seed,reps=int(sys.argv[5]),int(sys.argv[6])
rng=np.random.default_rng(seed); n=2*e+n1; I=np.eye(n); m=I[:,:e]; ph=I[:,e:2*e]; R1=I[:,2*e:]; r3=np.sqrt(3)/2
bN=m/2+r3*ph; cN=m/2-r3*ph; Lsp=np.hstack([ph,R1])
def unp(v):
    i=0; X=v[i:i+(e+n1)*2].reshape(e+n1,2); i+=(e+n1)*2; Y=v[i:i+n1*2].reshape(n1,2); i+=n1*2; Z=v[i:i+n1*k].reshape(n1,k)
    L=Lsp@np.linalg.qr(X)[0]; return np.hstack([m,L]),np.hstack([bN,R1@np.linalg.qr(Y)[0]]),np.hstack([cN,R1@np.linalg.qr(Z)[0]]),L
def D(P,Q,d):
    s=np.linalg.svd(P.T@Q,compute_uv=False); s=np.concatenate([s,np.zeros(max(0,d-len(s)))])[:d]; return np.abs(s**2-.25).sum()
def Ds(v):
    A,B,C,L=unp(v); return np.array([D(A,B,e+2),D(A,C,e+2),D(B,C,e+2)])
def tr(v): A,B,C,L=unp(v); return np.trace(L.T@B@(B.T@C)@(C.T@L))+1/8
def ep(v): L=unp(v)[3]; return (L[e:2*e]**2).sum()-eps0
nv=(e+n1)*2+n1*2+n1*k; best=None
for _ in range(reps):
    x0=np.concatenate([rng.normal(size=nv),[.3]])
    cons=[{'type':'eq','fun':lambda x:tr(x[:-1])},{'type':'eq','fun':lambda x:ep(x[:-1])}]+[{'type':'ineq','fun':(lambda x,w=w:Ds(x[:-1])[w]-x[-1])} for w in range(3)]
    r=minimize(lambda x:-x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':300,'ftol':1e-10})
    if abs(tr(r.x[:-1]))<1e-7 and abs(ep(r.x[:-1]))<1e-7:
        d=Ds(r.x[:-1]); val=d.min()
        if best is None or val>best[0]: best=(val,np.round(d,4),r.x[:-1].copy())

A,B,C,L=unp(best[2]); B1=B[:,e:]; C1=C[:,e:]
hc=np.linalg.eigvalsh(L.T@C@C.T@L-np.eye(2)/4); hb=np.linalg.eigvalsh(L.T@B1@B1.T@L-np.eye(2)/4); hbc=np.linalg.eigvalsh(B1.T@C1@C1.T@B1-np.eye(2)/4)
print("eps=%.3f max-min=%.4f D=%s  eig H_C=%s  eig H*_B=%s  eig BC=%s"%(eps0,best[0],best[1],np.round(hc,4),np.round(hb,4),np.round(hbc,4)))
