"""Consistency: at the best true tail with D_AB >= 7/12 (D_AC + D_BC = 1.0650) the pointwise dual value min_mu ub(...) must be >= 1.0650;
and a global search (random points + Nelder-Mead) for the maximum over the parameters of min_mu ub(...) subject to D_AB >= 7/12, sigma >= 0,
independent of the box code.  Explains the too small value 0.9975 of dual_guid2.py."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from dual_bound import ub
rng=np.random.default_rng(3)
def dual(p,rA=True,rB=True):
    k8,k9,tA,tB,ph=p; a=[np.array([v]) for v in (k8,k9,tA,tB,ph)]
    f=lambda lm: ub(*a,np.array([np.exp(lm)]),rA,rB)[0]
    g=np.linspace(-3,7,41); v=[f(x) for x in g]; i=int(np.argmin(v)); r=minimize_scalar(f,bounds=(g[max(i-1,0)],g[min(i+1,40)]),method='bounded')
    return min(r.fun,v[i],ub(*a,np.array([0.]),rA,rB)[0])
def D(X,Y): return np.abs(np.linalg.svd(X.conj().T@Y,compute_uv=False)[:2]**2-.25).sum()
best=(0,)
for rep in range(16):
    nn,k=[(4,2),(5,3)][rep%2]; dims=[2,2,k]
    def unp(v):
        out=[];i=0
        for d in dims: out.append(np.linalg.qr(v[i:i+nn*d].reshape(nn,d))[0]); i+=nn*d
        return out
    def tr(v): A,B,C=unp(v); return np.trace((A.T@B)@(B.T@C)@(C.T@A))+1/8
    r=minimize(lambda v:-(D(unp(v)[0],unp(v)[2])+D(unp(v)[1],unp(v)[2])),rng.normal(size=nn*sum(dims)),constraints=[{'type':'eq','fun':tr},{'type':'ineq','fun':lambda v:D(unp(v)[0],unp(v)[1])-7/12}],method='SLSQP',options={'maxiter':250})
    if abs(tr(r.x))<1e-8 and D(unp(r.x)[0],unp(r.x)[1])>7/12-1e-7 and -r.fun>best[0]: best=(-r.fun,k,unp(r.x))
val,k,(A,B,C)=best; U,s,Vh=np.linalg.svd(A.T@B); u,v=A@U,B@Vh.T; PC=C@C.T
def par(Q,w):
    e,T=np.linalg.eigh(Q.T@PC@Q-np.eye(2)/4); return e,(Q@T[:,1])
eA,a=par(A,u); eB,b=par(B,v); a9,a8,b9,b8=u[:,0]@a,u[:,1]@a,v[:,0]@b,v[:,1]@b
tA,tB=2*np.arctan2(abs(a8),abs(a9)),2*np.arctan2(abs(b8),abs(b9)); ph=0. if (a8*a9)*(b8*b9)>=0 else np.pi
p=(s[1],s[0],tA,tB,ph); print("true optimum %.5f (k=%d), eig A %s eig B %s, params %s, pointwise dual %.5f"%(val,k,np.round(eA,3),np.round(eB,3),np.round(p,3),dual(p)))
def obj(p):
    q=np.clip(p,[0,0,0,0,0],[1,1,np.pi,np.pi,np.pi]); pen=np.abs(np.asarray(p)-q).sum()*5; k8,k9=sorted(q[:2])
    g1=max(0,7/12-abs(k8*k8-.25)-abs(k9*k9-.25)); g2=max(0,(k8-.5)**2+(k9-.5)**2-.25); return -dual((k8,k9,*q[2:]))+20*(g1+g2)+pen
sols=[]
import time; t0=time.time()
starts=[np.array(p)]
while time.time()-t0<60:
    x=starts.pop() if starts else min((np.array([rng.uniform(0,1),rng.uniform(.6,1),*rng.uniform(0,np.pi,3)]) for _ in range(12)),key=obj)
    r=minimize(obj,x,method='Nelder-Mead',options={'maxiter':250,'xatol':1e-5,'fatol':1e-7}); sols.append((-r.fun,np.round(r.x,3)))
sols.sort(key=lambda t:-t[0]); print("max over parameters of the pointwise dual (local search from %d starts): %.5f at %s; next %s"%(len(sols),sols[0][0],sols[0][1],[round(float(z[0]),4) for z in sols[1:5]]))
