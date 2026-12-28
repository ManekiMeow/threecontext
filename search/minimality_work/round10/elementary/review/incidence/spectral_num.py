"""numerical control of the steps of the spectral proofs (no part of the proof).  usage: spectral_num.py SECONDS SEED"""
import sys,time,numpy as np; from scipy.optimize import minimize
T=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); t0=time.time()
def plane(m,k,cx):
    X=rng.normal(size=(m,k))+(1j*rng.normal(size=(m,k)) if cx else 0); return np.linalg.qr(X)[0]
pr=lambda X:X@X.conj().T
def triple(m,cx):
    """nine-planes in different positions: independent, near three lines of a plane, with common directions, near each other"""
    kind=rng.integers(5); U=plane(m,m,cx); out=[]
    for i in range(3):
        if kind==0 or m<18: out.append(plane(m,9,cx)); continue
        w=rng.uniform(0,np.pi,9) if kind==1 else np.full(9,2*np.pi*i/3)+rng.normal(size=9)*rng.choice([0,.05,.4]) if kind==2 else rng.choice([0,np.pi/2,np.pi/3,2*np.pi/3],9) if kind==3 else rng.uniform(0,np.pi,9)*rng.choice([.1,1])
        X=np.zeros((m,9),complex if cx else float); X[:9]=np.diag(np.cos(w)); X[9:18]=np.diag(np.sin(w)); s=rng.choice([0,1e-3,.1]); X=X+s*(rng.normal(size=(m,9))+(1j*rng.normal(size=(m,9)) if cx else 0)); out.append(U@np.linalg.qr(X)[0])
    return out
# Lemma 1.4: smallest value of 8 Re tr ABC - (ranks - 2D), A the best projection for given B,C
low=9e9; n=0
while time.time()-t0<T*.15:
    D=rng.integers(2,9); cx=bool(rng.integers(2)); B=pr(plane(D,rng.integers(0,D+1),cx)); C=pr(plane(D,rng.integers(0,D+1),cx))
    w=np.linalg.eigvalsh(4*(B@C+C@B)-np.eye(D)); low=min(low,w[w<0].sum()-np.trace(B).real-np.trace(C).real+2*D); n+=1
print('Lemma 1.4: %d pairs, smallest slack %.4f'%(n,low))
# Lemma M in dimension 18 and the comparison of section 2 in dimension 18+q
lm=[9e9]*3; lc=[9e9]*3; lw=[9e9]*2; n=0
while time.time()-t0<T*.45:
    n+=1; cx=bool(rng.integers(2)); s=np.linalg.eigvalsh(2*sum(map(pr,triple(18,cx)))-3*np.eye(18)); pos=s.clip(0)
    lm=[min(lm[0],s[0]+pos[-3:].sum()),min(lm[1],s[:2].sum()+pos[-6:].sum()),min(lm[2],-s[-1]+(-s[:3]).clip(0).sum())]
    q=int(rng.integers(1,10)); m=18+q; s=np.linalg.eigvalsh(2*sum(map(pr,triple(m,cx)))-3*np.eye(m)); 
    if s[0]<-3+1e-9: continue
    e=(3+s[:q]).sum(); y=s[q:]; pos=y.clip(0); lc=[min(lc[0],y[0]+pos[-3:].sum()+e),min(lc[1],y[:2].sum()+pos[-6:].sum()+e),min(lc[2],-y[-1]+(-y[:3]).clip(0).sum())]; lw[0]=min(lw[0],e+y.sum()+1e-12)
print('majorization in dimension 18: %d triples, smallest slacks'%n,np.round(lm,6)); print('comparison in dimension 19..27: smallest slacks',np.round(lc,6),'sum of the unmarked eigenvalues + e =',lw[0])
# attempts to violate the two bounds
best={}
def run(what,q,cx,seed):
    m=18+q; k=9; r=np.random.default_rng(seed); z0=[]
    for i in range(3):
        X=np.zeros((m,k)); X[:9]=np.cos(2*np.pi*i/3)*np.eye(9); X[9:18]=np.sin(2*np.pi*i/3)*np.eye(9); s=r.choice([.1,.3,.6,1.,2.]); X=X+s*r.normal(size=X.shape); z0+=[X.ravel(),s*r.normal(size=m*k)] if cx else [X.ravel()]
    z=np.concatenate(z0); lam,mu=(6.,400.) if what=='Q' else (2.,50.)
    def dec(z): z=z.reshape(3,-1); return [(a[:m*k]+1j*a[m*k:]).reshape(m,k) if cx else a.reshape(m,k) for a in z]
    def f(z):
        X=dec(z); G=[np.linalg.inv(a.conj().T@a) for a in X]; W=[a@g for a,g in zip(X,G)]; P=[w@a.conj().T for w,a in zip(W,X)]; S=sum(P); c=np.trace(P[0]@P[1]@P[2])+1
        if what=='Q': v=np.trace(S@S).real; D=2*S
        else: w,V=np.linalg.eigh(S); v=w[-1]; D=np.outer(V[:,-1],V[:,-1].conj())
        out=[]
        for i,H in enumerate((P[1]@P[2],P[2]@P[0],P[0]@P[1])):
            M=-D+(lam+mu*c.real)*(H+H.conj().T)/2+mu*c.imag*(H-H.conj().T)/2j; g=2*(M@W[i]-P[i]@(M@W[i])); out+=[g.real.ravel()]+([g.imag.ravel()] if cx else [])
        return -v+lam*c.real+mu/2*abs(c)**2,np.concatenate(out)
    for it in range(25):
        z=minimize(f,z,jac=True,method='L-BFGS-B',options=dict(maxiter=300,maxcor=20)).x; X=dec(z); P=[pr(np.linalg.qr(a)[0]) for a in X]; c=np.trace(P[0]@P[1]@P[2]).real+1; lam+=mu*c; mu=min(1.5*mu,6000)
        if abs(c)<1e-8 and it>4: break
    S=sum(P); s=np.linalg.eigvalsh(S); return c,(np.trace(S@S).real-27+6) if what=='Q' else s[-1]
j=0
while time.time()-t0<T:
    what='QF'[j%2]; q=(0,1,2,4)[j//2%4]; cx=bool(j//8%2); c,v=run(what,q,cx,1000*int(sys.argv[2])+j); j+=1
    if abs(c)<1e-6: k=(what,q); b=best.get(k,(0,-9)); best[k]=(b[0]+1,max(b[1],v))
for k,v in sorted(best.items()): print('maximum of',{'Q':'Q (bound 20.25)','F':'F off psi (bound 2.05)'}[k[0]],'dimension',19+k[1],'runs',v[0],'largest value %.6f'%v[1])
