"""GUIDANCE ONLY (local optimisation). RG-RELAX: maximise eps = tr(P_phat P_L) subject to the constraint and
D_BC >= 7/12 and D_Y >= th for Y in the list given (AB, AC).  usage: opt_epsmax.py m k seed reps which(AB|AC|ABAC) th"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m,k=int(sys.argv[1]),int(sys.argv[2]); seed,reps=int(sys.argv[3]),int(sys.argv[4]); which=sys.argv[5]; th=float(sys.argv[6])
n1=6; rng=np.random.default_rng(seed); n=m+n1; I=np.eye(n); ph=I[:,:m]; R1=I[:,m:]; r3=np.sqrt(3)/2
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
idx={'AB':[0],'AC':[1],'ABAC':[0,1]}[which]
nv=n*2+n1*2+n1*k; best=None
for _ in range(reps):
    x0=rng.normal(size=nv)
    cons=[{'type':'eq','fun':con},{"type":"ineq","fun":lambda x:Ds(x)[2]-7/12}]+[{'type':'ineq','fun':(lambda x,w=w:Ds(x)[w]-th)} for w in idx]
    r=minimize(lambda x:-eps(x),x0,constraints=cons,method='SLSQP',options={'maxiter':500,'ftol':1e-12})
    d=Ds(r.x)
    if abs(con(r.x))<1e-8 and d[2]>7/12-1e-7 and all(d[w]>th-1e-7 for w in idx):
        if best is None or eps(r.x)>best[0]: best=(eps(r.x),np.round(d,4))
print("EPSMAX m=%d k=%d with D_BC>=7/12 and %s>=%.4f: max eps = %s D=%s"%(m,k,which,th,None if best is None else round(best[0],5),None if best is None else best[1]),flush=True)
