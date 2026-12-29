"""GUIDANCE ONLY. Feasibility of a box-wise certificate built on LEMMA TF + PHI_AB (eps eliminated):
 cert(config) = min_{lam>=0, mu>0} max_{eps in [0, emax]} [ lam*PHI_AB(h,eps) + F0(W,WB,mu) + (sqrt3/2)sqrt(eps*a2) - (3/4)mu eps ]
                - (7/12)(2+lam),
 config = (k8, k9 principal cosines of (L,B1) in V; W = contraction on L with eigenvalues (w1,w2) and eigvector angle (t,phi);
 WB = +1 or reflection(t')); emax = min(0.1479, (4/3)(a8+a9-1/4)).  cert < 0 means: certified (no configuration with all three
 numbers > 7/12 there).  Adversarial search: random starts + Nelder-Mead maximising cert.
 usage: explore_cert.py m mode seed starts   mode: 'p' (w1=+1, m=1), 'n' (w1=-1, m=1), 'g' (w1,w2 free; m=2)"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
m=int(sys.argv[1]); mode=sys.argv[2]; seed=int(sys.argv[3]); NS=int(sys.argv[4]); EH=0.1479
rng=np.random.default_rng(seed); r3=np.sqrt(3)/2
wg=np.linspace(-1,1,61); WG1,WG2=np.meshgrid(wg,wg); sel=WG1>=WG2; WG1=WG1[sel]; WG2=WG2[sel]
lams=np.array([0,0.1,0.25,0.5,1,2,4,8,16,40]); mus=np.exp(np.linspace(np.log(1e-2),np.log(800),60))
def frame(k8,k9):
    b=np.arccos([k8,k9])/2
    u=np.zeros((4,2)); v=np.zeros((4,2))
    u[0,0]=np.cos(b[0]);u[1,0]=np.sin(b[0]);u[2,1]=np.cos(b[1]);u[3,1]=np.sin(b[1])
    v[0,0]=np.cos(b[0]);v[1,0]=-np.sin(b[0]);v[2,1]=np.cos(b[1]);v[3,1]=-np.sin(b[1])
    return u.astype(complex),v.astype(complex)
def cert(x,tb,full=False):
    th8,th9,t,ph,tB,w1,w2=x
    k8,k9=np.cos(2*np.clip([th8,th9],0,np.pi/4)) if False else np.cos(np.clip([th8,th9],0,np.pi/2))
    k8,k9=min(k8,k9),max(k8,k9)
    a8,a9=k8*(1-k8),k9*(1-k9); emax=min(EH,(4/3)*(a8+a9-.25))
    if emax<0: return -1.0   # infeasible pair
    w1=np.clip(w1,-1,1); w2=np.clip(w2,-1,1)
    if mode=='p': w1=1.
    if mode=='n': w1=-1.
    u,v=frame(k8,k9); PL=u@u.conj().T; PB=v@v.conj().T; Lam=PL@PB+PB@PL
    e=np.cos(t/2)*u[:,1]+np.exp(1j*ph)*np.sin(t/2)*u[:,0]; E=np.outer(e,e.conj()); W=w1*E+w2*(PL-E)
    if tb=='p': WB=PB
    else:
        wv=np.cos(tB/2)*v[:,1]+np.sin(tB/2)*v[:,0]; WB=2*np.outer(wv,wv.conj())-PB
    trW=w1+w2; trB=np.trace(WB).real; a2=2-w1*w1-w2*w2
    F0=np.array([ (lambda ev:ev[ev>0].sum())(np.linalg.eigvalsh(W+WB-mu*Lam))-mu/4-trW/4-trB/4 for mu in mus])
    h=np.array([k9*k9-.25,k8*k8-.25]); th=np.abs(h).sum()
    eg=np.linspace(0,emax,41)
    phi=np.minimum(np.minimum(th+.75*eg, 2*np.maximum(h[0]+.75*eg,0)+2*np.maximum(h[1]+.75*eg,0)-h.sum()-.75*eg)+r3*np.sqrt(m*eg),
                   th+np.sqrt(.75*eg*(m+.75*eg)))
    # PHI** : max over sorted contraction eigenvalues w1>=w2 of w1 h1 + w2 h2 + (3/4) eps w1 + (sqrt3/2) sqrt(eps c(w))
    cw=(np.minimum(2-WG1**2-WG2**2,2*np.maximum(1-WG1**2,1-WG2**2)) if m==2 else np.maximum(1-WG1**2,1-WG2**2))
    lin=WG1*h[0]+WG2*h[1]
    phi2=(lin[:,None]+.75*eg[None,:]*WG1[:,None]+r3*np.sqrt(eg[None,:]*cw[:,None])).max(axis=0)
    phi=np.minimum(phi,phi2)
    # value[lam,mu,eps]
    val=lams[:,None,None]*phi[None,None,:]+F0[None,:,None]+r3*np.sqrt(eg*a2)[None,None,:]-.75*mus[None,:,None]*eg[None,None,:]\
        -(7/12)*(2+lams[:,None,None])
    mm=val.max(axis=2); i,j=np.unravel_index(mm.argmin(),mm.shape)
    return (mm[i,j],lams[i],mus[j],emax) if full else mm[i,j]
best=(-9,None)
for s in range(NS):
    tb=rng.choice(['p','r'])
    while True:
        x0=np.array([rng.uniform(0,np.pi/2),rng.uniform(0,np.pi/2),rng.uniform(0,np.pi),rng.uniform(0,np.pi),rng.uniform(0,np.pi),
                     rng.uniform(-1,1),rng.uniform(-1,1)])
        if cert(x0,tb)>-0.9: break
    r=minimize(lambda x:-cert(x,tb),x0,method='Nelder-Mead',options={'maxiter':400,'xatol':1e-4,'fatol':1e-6})
    c=cert(r.x,tb,True)
    if c[0]>best[0]: best=(c[0],tb,np.round(r.x,4),c[1:])
print("m=%d mode=%s: adversarial max of cert over %d starts = %.4f  (WB %s, x=%s, lam/mu/emax=%s)"%(m,mode,NS,best[0],best[1],best[2],np.round(best[3],4)),flush=True)
