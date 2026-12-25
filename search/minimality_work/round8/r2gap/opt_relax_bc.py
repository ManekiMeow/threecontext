"""GUIDANCE ONLY (local optimisation, no proof).  RG-RELAX with the tilt FREE: maximise min(D_AB, D_AC, D_BC) over
L (2-dim in span(phat_1..phat_m) + R1), B1 (2-dim in R1), C1 (k-dim in R1), real, with
D_AY = tr|F_Y^T P_L F_Y - (1/4)(0 + 1_{Y1})| (- (k-2)/4 for C), D_BC = tr|P_B1 P_C1 P_B1 - 1/4|,
constraint Re tr(P_L P_B1 P_C1) + (3/8) tr(P_phat P_L) = -1/8.  Reports the best value and its eps = tr(P_phat P_L).
usage: opt_relax.py m n1 k seed reps [eps_min]"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m,n1,k=[int(v) for v in sys.argv[1:4]]; seed,reps=int(sys.argv[4]),int(sys.argv[5]); emin=float(sys.argv[6]) if len(sys.argv)>6 else 0.
rng=np.random.default_rng(seed); n=m+n1; I=np.eye(n); ph=I[:,:m]; R1=I[:,m:]; r3=np.sqrt(3)/2
def unp(v):
    i=0; X=v[i:i+n*2].reshape(n,2); i+=n*2; Y=v[i:i+n1*2].reshape(n1,2); i+=n1*2; Z=v[i:i+n1*k].reshape(n1,k)
    return np.linalg.qr(X)[0],R1@np.linalg.qr(Y)[0],R1@np.linalg.qr(Z)[0]
tn=lambda M:np.abs(np.linalg.eigvalsh(M)).sum()
def Ds(v):
    L,B1,C1=unp(v); PL=L@L.T
    FB=np.hstack([r3*ph,B1]); FC=np.hstack([-r3*ph,C1])
    pB=np.diag(np.r_[np.zeros(m),np.ones(2)])/4; pC=np.diag(np.r_[np.zeros(m),np.ones(k)])/4
    return np.array([tn(FB.T@PL@FB-pB),tn(FC.T@PL@FC-pC)-(k-2)/4,tn(B1.T@C1@C1.T@B1-np.eye(2)/4)])
def con(v): L,B1,C1=unp(v); PL=L@L.T; return np.trace(PL@B1@B1.T@C1@C1.T)+.375*np.trace(ph.T@PL@ph)+1/8
def eps(v): L=unp(v)[0]; return (L[:m]**2).sum()
nv=n*2+n1*2+n1*k; best=None
for _ in range(reps):
    x0=np.concatenate([rng.normal(size=nv),[.3]])
    cons=[{'type':'eq','fun':lambda x:con(x[:-1])},{'type':'ineq','fun':lambda x:eps(x[:-1])-emin}]+[{'type':'ineq','fun':(lambda x,w=w:Ds(x[:-1])[w]-x[-1])} for w in range(2)]+[{"type":"ineq","fun":lambda x:Ds(x[:-1])[2]-7/12}]
    r=minimize(lambda x:-x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':400,'ftol':1e-11})
    if abs(con(r.x[:-1]))<1e-8 and eps(r.x[:-1])>emin-1e-8:
        d=Ds(r.x[:-1]); val=d[:2].min()
        if best is None or val>best[0]: best=(val,np.round(d,4),round(eps(r.x[:-1]),5))
print("RELAX-BC(D_BC>=7/12, max min(D_AB,D_AC)) m=%d n1=%d k=%d eps>=%.3f: max-min=%.4f D=%s at eps=%s"%(m,n1,k,emin,best[0],best[1],best[2]),flush=True)
