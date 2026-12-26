"""GUIDANCE ONLY. The 5-parameter certificate (round-6 parameter space): W_A a SIGN operator on L (type p, n or reflection
(t,phi)), W_B = +1 or reflection(t'), worst-case penalty a2 := m; eps eliminated EXACTLY (uniform in eps >= 0):
 cert = min_{lam>=0, mu>lam} F0(W_A,W_B,mu) + Q(lam,mu) - (7/12)(2+lam),
 Q = max_{w1>=w2 in [-1,1]} lam(w1 h1 + w2 h2) + (lam sqrt(c(w)) + sqrt(m))^2/(4(mu - lam w1)), c(w) = min(2-w1^2-w2^2, m max(1-w_i^2)).
 usage: explore_cert5.py m WAtype(p|n|r) seed starts"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m=int(sys.argv[1]); ta=sys.argv[2]; seed=int(sys.argv[3]); NS=int(sys.argv[4])
rng=np.random.default_rng(seed)
lams=np.array([0,0.1,0.25,0.5,0.75,1,1.5,2,3,4,8,16,40]); mus=np.exp(np.linspace(np.log(1e-2),np.log(800),70))
wg=np.linspace(-1,1,81); WG1,WG2=np.meshgrid(wg,wg); sel=WG1>=WG2; WG1=WG1[sel]; WG2=WG2[sel]
CW=np.minimum(2-WG1**2-WG2**2,m*np.maximum(1-WG1**2,1-WG2**2))
def frame(k8,k9):
    b=np.arccos([k8,k9])/2
    u=np.zeros((4,2)); v=np.zeros((4,2))
    u[0,0]=np.cos(b[0]);u[1,0]=np.sin(b[0]);u[2,1]=np.cos(b[1]);u[3,1]=np.sin(b[1])
    v[0,0]=np.cos(b[0]);v[1,0]=-np.sin(b[0]);v[2,1]=np.cos(b[1]);v[3,1]=-np.sin(b[1])
    return u.astype(complex),v.astype(complex)
def cert(x,tb,full=False):
    th8,th9,t,ph,tB=x
    k8,k9=np.cos(np.clip([th8,th9],0,np.pi/2)); k8,k9=min(k8,k9),max(k8,k9)
    if k8*(1-k8)+k9*(1-k9)<0.25: return -1.0
    u,v=frame(k8,k9); PL=u@u.conj().T; PB=v@v.conj().T; Lam=PL@PB+PB@PL
    if ta=='p': W=PL
    elif ta=='n': W=-PL
    else:
        e=np.cos(t/2)*u[:,1]+np.exp(1j*ph)*np.sin(t/2)*u[:,0]; W=2*np.outer(e,e.conj())-PL
    if tb=='p': WB=PB
    else:
        wv=np.cos(tB/2)*v[:,1]+np.sin(tB/2)*v[:,0]; WB=2*np.outer(wv,wv.conj())-PB
    trW=np.trace(W).real; trB=np.trace(WB).real
    F0=np.array([(lambda ev:ev[ev>0].sum())(np.linalg.eigvalsh(W+WB-mu*Lam))-mu/4-trW/4-trB/4 for mu in mus])
    h1,h2=k9*k9-.25,k8*k8-.25
    best=(9,None)
    for lam in lams:
        lin=lam*(WG1*h1+WG2*h2); num=(lam*np.sqrt(CW)+np.sqrt(m))**2
        for j,mu in enumerate(mus):
            if mu<=lam: continue
            Q=(lin+num/(4*(mu-lam*WG1))).max()
            val=F0[j]+Q-(7/12)*(2+lam)
            if val<best[0]: best=(val,(lam,mu))
    return best if full else best[0]
best=(-9,None)
for s in range(NS):
    tb=rng.choice(['p','r'])
    while True:
        x0=np.array([rng.uniform(0,np.pi/2),rng.uniform(0,np.pi/2),rng.uniform(0,np.pi),rng.uniform(0,np.pi),rng.uniform(0,np.pi)])
        if cert(x0,tb)>-0.9: break
    r=minimize(lambda x:-cert(x,tb),x0,method='Nelder-Mead',options={'maxiter':300,'xatol':1e-4,'fatol':1e-6})
    c=cert(r.x,tb,True)
    if c[0]>best[0]: best=(c[0],tb,np.round(r.x,4),c[1])
print("5-param cert m=%d W_A=%s: adversarial max over %d starts = %.4f (WB %s, x=%s, lam,mu=%s)"%(m,ta,NS,best[0],best[1],best[2],best[3]),flush=True)
