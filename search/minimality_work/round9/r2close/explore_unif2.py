"""GUIDANCE ONLY. Sharper eps-free bound (compression+pinching, uniform in eps):
 lambda*D_AB + D_AC + D_BC <= lambda*th + F0(W,WB,mu) + (lambda*sqrt(m) + a)^2/(4(mu-lambda)),
 F0 = tr(iota W iota^* + WB - mu*Lam)_+ - mu/4 - trW/4 - trWB/4, W = s e e^* + w e' e'^* (contraction on L), a^2 = 1-w^2.
 Report max over configs of min over (lambda, mu) of bound - (7/12)(2+lambda); configs random; w scanned."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
m=int(sys.argv[1]); seed=int(sys.argv[2]); N=int(sys.argv[3]); S=float(sys.argv[4])
rng=np.random.default_rng(seed)
def frame(k8,k9):
    b=np.arccos([k8,k9])/2
    u=np.zeros((4,2)); v=np.zeros((4,2))
    u[0,0]=np.cos(b[0]);u[1,0]=np.sin(b[0]);u[2,1]=np.cos(b[1]);u[3,1]=np.sin(b[1])
    v[0,0]=np.cos(b[0]);v[1,0]=-np.sin(b[0]);v[2,1]=np.cos(b[1]);v[3,1]=-np.sin(b[1])
    return u.astype(complex),v.astype(complex)
lams=[0,0.25,0.5,1,2,4,8]; mus=np.exp(np.linspace(np.log(1e-2),np.log(600),70))
def run(k8,k9,tA,phA,tb,tB):
    u,v=frame(k8,k9); PL=u@u.conj().T; PB=v@v.conj().T; Lam=PL@PB+PB@PL
    e=np.cos(tA/2)*u[:,1]+np.exp(1j*phA)*np.sin(tA/2)*u[:,0]; E=np.outer(e,e.conj()); Ep=PL-E
    if tb=='p': WB=PB
    else:
        w=np.cos(tB/2)*v[:,1]+np.sin(tB/2)*v[:,0]; WB=2*np.outer(w,w.conj())-PB
    th=abs(k8**2-.25)+abs(k9**2-.25); trB=np.trace(WB).real
    worst=-1e9
    for w in np.linspace(-1,1,21):
        W=S*E+w*Ep; a=np.sqrt(max(1-w*w,0)); trW=S+w
        best=1e9
        for lam in lams:
            for mu in mus:
                if mu<=lam: continue
                ev=np.linalg.eigvalsh(W+WB-mu*Lam); F0=ev[ev>0].sum()-mu/4-trW/4-trB/4
                val=lam*th+F0+(lam*np.sqrt(m)+a)**2/(4*(mu-lam))-(7/12)*(2+lam)
                best=min(best,val)
        worst=max(worst,best)
    return worst
W=(-1e9,None)
for it in range(N):
    while True:
        k8,k9=np.sort(rng.uniform(0,1,2))
        if k8*(1-k8)+k9*(1-k9)>=0.25: break
    tb=rng.choice(['p','r']); tA,phA,tB=rng.uniform(0,np.pi,3)
    val=run(k8,k9,tA,phA,tb,tB)
    if val>W[0]: W=(val,(round(k8,3),round(k9,3),round(tA,3),round(phA,3),tb,round(tB,3)))
print("m=%d s=%+d: worst over %d configs of min_mult(bound-target) = %.4f at %s"%(m,S,N,W[0],W[1]),flush=True)
