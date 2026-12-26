"""GUIDANCE ONLY. Certificate V3 = the one a 5-parameter branch and bound would use (box parameters: theta8, theta9 of the pair
(L,B1) in V, eigenvector e = (t,phi) of W_LL, reflection angle t' of W_B or W_B = +1); the eigenvalues of W_LL are eliminated by
convexity of F0 (chord / bilinear interpolation between sign types sharing e) against the concave coupling penalty:
 m=1, W_LL = s e e^* + w e'e'^*:  C-part <= (f+ + f-)/2 + sqrt(((f+ - f-)/2)^2 + 3eps/4)     (RG-OMEGA, c = (sqrt3/2)sqrt(eps))
 m=2, W_LL = w1 e e^* + w2 e'e'^*: C-part <= max_w [bilinear(F0 at the 4 sign types) + (sqrt3/2) sqrt(eps c(w))]
 total(lam,mu,eps) = C-part - (3/4) mu eps + lam*PHI**(h,eps) - (7/12)(2+lam), eps in [0, emax], emax = min(0.1479,(4/3)(a8+a9-1/4)).
 cert = min_{lam,mu} max_eps total.  usage: explore_v3.py m s(+1|-1|0 for m=2) seed starts"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m=int(sys.argv[1]); S=int(sys.argv[2]); seed=int(sys.argv[3]); NS=int(sys.argv[4]); EH=0.1479; r3=np.sqrt(3)/2
rng=np.random.default_rng(seed)
lams=np.array([0,0.1,0.25,0.5,0.75,1,1.5,2,3,4,8,16,40]); mus=np.exp(np.linspace(np.log(1e-2),np.log(800),60))
wg=np.linspace(-1,1,41); WG1,WG2=np.meshgrid(wg,wg); WG1=WG1.ravel(); WG2=WG2.ravel()
srt=WG1>=WG2; SW1=WG1[srt]; SW2=WG2[srt]; SCW=np.minimum(2-SW1**2-SW2**2,m*np.maximum(1-SW1**2,1-SW2**2))
CWall=np.minimum(2-WG1**2-WG2**2,2*np.maximum(1-WG1**2,1-WG2**2))
def frame(k8,k9):
    b=np.arccos([k8,k9])/2
    u=np.zeros((4,2)); v=np.zeros((4,2))
    u[0,0]=np.cos(b[0]);u[1,0]=np.sin(b[0]);u[2,1]=np.cos(b[1]);u[3,1]=np.sin(b[1])
    v[0,0]=np.cos(b[0]);v[1,0]=-np.sin(b[0]);v[2,1]=np.cos(b[1]);v[3,1]=-np.sin(b[1])
    return u.astype(complex),v.astype(complex)
def F0s(W,WB,Lam,trB):
    trW=np.trace(W).real
    return np.array([(lambda ev:ev[ev>0].sum())(np.linalg.eigvalsh(W+WB-mu*Lam))-mu/4-trW/4-trB/4 for mu in mus])
def cert(x,tb,full=False):
    th8,th9,t,ph,tB=x
    k8,k9=np.cos(np.clip([th8,th9],0,np.pi/2)); k8,k9=min(k8,k9),max(k8,k9)
    emax=min(EH,(4/3)*(k8*(1-k8)+k9*(1-k9)-.25))
    if emax<0: return -1.0
    u,v=frame(k8,k9); PL=u@u.conj().T; PB=v@v.conj().T; Lam=PL@PB+PB@PL
    e=np.cos(t/2)*u[:,1]+np.exp(1j*ph)*np.sin(t/2)*u[:,0]; E=np.outer(e,e.conj())
    if tb=='p': WB=PB
    else:
        wv=np.cos(tB/2)*v[:,1]+np.sin(tB/2)*v[:,0]; WB=2*np.outer(wv,wv.conj())-PB
    trB=np.trace(WB).real
    eg=np.linspace(0,emax,31)
    if m==1:
        if S==1:
            fp,fm=F0s(PL,WB,Lam,trB),F0s(2*E-PL,WB,Lam,trB)
            Cp=(fp+fm)[:,None]/2+np.sqrt(((fp-fm)[:,None]/2)**2+.75*eg[None,:])          # [mu, eps]
        else:
            # s=-1: W = -E + w (PL-E); three points w = 1, 0, -1; piecewise chord on [-1,0], [0,1], then max with c sqrt(1-w^2)
            f1,f0,fm=F0s(PL-2*E,WB,Lam,trB),F0s(-E,WB,Lam,trB),F0s(-PL,WB,Lam,trB)
            wq=np.linspace(-1,1,201); c=r3*np.sqrt(eg)
            ch=np.where(wq[None,:]>=0, f0[:,None]+wq[None,:]*(f1-f0)[:,None], f0[:,None]-wq[None,:]*(fm-f0)[:,None])   # [mu,w]
            Cp=(ch[:,:,None]+c[None,None,:]*np.sqrt(1-wq**2)[None,:,None]).max(axis=1)
    else:
        f11,f1m,fm1,fmm=F0s(PL,WB,Lam,trB),F0s(2*E-PL,WB,Lam,trB),F0s(PL-2*E,WB,Lam,trB),F0s(-PL,WB,Lam,trB)
        a=(1+WG1)/2; b=(1+WG2)/2
        bil=(a*b)[None,:]*f11[:,None]+(a*(1-b))[None,:]*f1m[:,None]+((1-a)*b)[None,:]*fm1[:,None]+((1-a)*(1-b))[None,:]*fmm[:,None]
        Cp=(bil[:,:,None]+r3*np.sqrt(eg[None,None,:]*CWall[None,:,None])).max(axis=1)
    h1,h2=k9*k9-.25,k8*k8-.25
    phi=(SW1[:,None]*h1+SW2[:,None]*h2+.75*eg[None,:]*SW1[:,None]+r3*np.sqrt(eg[None,:]*SCW[:,None])).max(axis=0)
    tot=Cp[None,:,:]-.75*mus[None,:,None]*eg[None,None,:]+lams[:,None,None]*phi[None,None,:]-(7/12)*(2+lams[:,None,None])
    mm=tot.max(axis=2); i,j=np.unravel_index(mm.argmin(),mm.shape)
    return (mm[i,j],lams[i],mus[j],emax) if full else mm[i,j]
best=(-9,None)
for s in range(NS):
    tb=rng.choice(['p','r'])
    while True:
        x0=np.array([rng.uniform(0,np.pi/2),rng.uniform(0,np.pi/2),rng.uniform(0,np.pi),rng.uniform(0,np.pi),rng.uniform(0,np.pi)])
        if cert(x0,tb)>-0.9: break
    r=minimize(lambda x:-cert(x,tb),x0,method='Nelder-Mead',options={'maxiter':300,'xatol':1e-4,'fatol':1e-6})
    c=cert(r.x,tb,True)
    if c[0]>best[0]: best=(c[0],tb,np.round(r.x,4),np.round(c[1:],4))
print("V3 m=%d s=%+d: adversarial max of cert over %d starts = %.4f (WB %s, x=%s, lam/mu/emax=%s)"%(m,S,NS,best[0],best[1],best[2],best[3]),flush=True)
