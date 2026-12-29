"""GUIDANCE ONLY. Test whether the uniform-in-eps bound can certify:
 lambda*D_AB + D_AC + D_BC <= lambda*th + F0(WA,WB,mu) + max_eps[lambda*lAB(eps) + (3/4)eps(1-mu) + (sqrt3/2)sqrt(m eps)]
 where th = sum|k_j^2-1/4| for the pair (L,B1) in V, F0 = tr(WA+WB-mu*Lam)_+ - mu/4 - trWA/4 - trWB/4.
 We need min_{lambda,mu} [bound - (7/12)(2+lambda)] < 0 for every configuration (k8,k9,WA,WB)."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m=int(sys.argv[1]); seed=int(sys.argv[2]); N=int(sys.argv[3]); EH=0.1479; TA=list(sys.argv[4])
rng=np.random.default_rng(seed)
def frame(k8,k9):
    b=np.arccos([k8,k9])/2
    # basis p8,m8,p9,m9
    u=np.zeros((4,2)); v=np.zeros((4,2))
    u[0,0]=np.cos(b[0]);u[1,0]=np.sin(b[0]);u[2,1]=np.cos(b[1]);u[3,1]=np.sin(b[1])
    v[0,0]=np.cos(b[0]);v[1,0]=-np.sin(b[0]);v[2,1]=np.cos(b[1]);v[3,1]=-np.sin(b[1])
    return u.astype(complex),v.astype(complex)
def Wop(F,typ,t=0.,ph=0.):
    P=F@F.conj().T
    if typ=='p': return P
    if typ=='n': return -P
    w=np.cos(t/2)*F[:,1]+np.exp(1j*ph)*np.sin(t/2)*F[:,0]
    return 2*np.outer(w,w.conj())-P
eg=np.linspace(0,EH,400); sq=np.sqrt(eg)
def excess(lam,mu,eta):
    lab=np.minimum(0.75*eg+0.375*eg/max(eta,1e-12), np.sqrt(0.75*eg*(m+0.75*eg)))
    return np.max(lam*lab+0.75*eg*(1-mu)+np.sqrt(3)/2*np.sqrt(m)*sq)
def cert(k8,k9,ta,tA,phA,tb,tB):
    u,v=frame(k8,k9); PL=u@u.conj().T; PB=v@v.conj().T; Lam=PL@PB+PB@PL
    WA=Wop(u,ta,tA,phA); WB=Wop(v,tb,tB,0.)
    th=abs(k8**2-.25)+abs(k9**2-.25); eta=min(abs(k8**2-.25),abs(k9**2-.25))
    trA=np.trace(WA).real; trB=np.trace(WB).real
    def F0(mu):
        ev=np.linalg.eigvalsh(WA+WB-mu*Lam); return ev[ev>0].sum()-mu/4-trA/4-trB/4
    best=(1e9,None)
    for lam in [0,0.25,0.5,1,2,4,8,16]:
        for mu in np.exp(np.linspace(np.log(1e-3),np.log(400),60)):
            val=lam*th+F0(mu)+excess(lam,mu,eta)-(7/12)*(2+lam)
            if val<best[0]: best=(val,(lam,mu))
    return best
worst=(-1e9,None)
for it in range(N):
    while True:
        k8,k9=np.sort(rng.uniform(0,1,2))
        if k8*(1-k8)+k9*(1-k9)>=0.25: break
    ta=rng.choice(TA); tb=rng.choice(['p','r'])
    tA,phA,tB=rng.uniform(0,np.pi,3)
    b=cert(k8,k9,ta,tA,phA,tb,tB)
    if b[0]>worst[0]: worst=(b[0],(round(k8,4),round(k9,4),ta,round(tA,3),round(phA,3),tb,round(tB,3)),b[1])
print("m=%d worst min_{lam,mu}(bound - target) over %d random configs: %.4f at %s mult %s"%(m,N,worst[0],worst[1],worst[2]))
