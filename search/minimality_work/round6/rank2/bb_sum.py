"""COMPUTER-ASSISTED LEMMA TAILSUM (branch and bound; same notation, parametrisation and error bounds as bb_tail.py).
Claim: A_R, B_R 2-dim, C_R any dim, Re tr(P_A P_B P_C) = -1/8  ==>  D_AB + D_AC + D_BC <= TARGET (numerical sup 7/4).
No restriction on D_AB; all sign types: W_A, W_B in {reflection 'r', +1 'p', -1 'm'} (A <-> B symmetry: unordered pairs).
On a box: D_AB <= max|k8^2-1/4| + max|k9^2-1/4|, and D_AC + D_BC <= the box bound of (*) with offset -(tr W_A + tr W_B)/4."""
import os,sys,time,itertools
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
import bb_tail
from bb_tail import hi_quad,feasible,MUS
bb_tail.TAU=-1.
def bound(L,H,mu,tyA,tyB):
    C=(L+H)/2; h=(H-L)/2; n=len(L)
    bl=np.arccos(np.clip(H[:,:2],0,1))/2; bh=np.arccos(np.clip(L[:,:2],0,1))/2; b=(bl+bh)/2; hb=(bh-bl)/2
    cp,cm=np.cos(b),np.sin(b); z=0*cp[:,0]; M=np.zeros((n,4,4),dtype=complex); off=0.; errs=[2*np.sqrt(2)*hb[:,0],2*np.sqrt(2)*hb[:,1]]
    err=2*np.sqrt(2)*np.sqrt((hb**2).sum(1)); ephi=z
    for ty,t,ph,sg in ((tyA,2,4,1),(tyB,3,None,-1)):
        u8=np.stack([cp[:,0],sg*cm[:,0],z,z],1); u9=np.stack([z,z,cp[:,1],sg*cm[:,1]],1)
        if ty=='r':
            th=C[:,t]; f=np.exp(1j*C[:,ph]) if ph is not None else np.ones(n)
            top=np.cos(th/2)[:,None]*u9+(f*np.sin(th/2))[:,None]*u8; bot=(f*np.cos(th/2))[:,None]*u8-np.sin(th/2)[:,None]*u9
            M+=top[:,:,None]*top[:,None,:].conj()-bot[:,:,None]*bot[:,None,:].conj(); err=err+h[:,t]; errs.append(h[:,t])
            if ph is not None:
                sm=np.where((L[:,t]<=np.pi/2)&(H[:,t]>=np.pi/2),1.,np.maximum(np.sin(L[:,t]),np.sin(H[:,t]))); ephi=sm*h[:,ph]; err=err+ephi
        else:
            s=1. if ty=='p' else -1.; M+=s*(u8[:,:,None]*u8[:,None,:]+u9[:,:,None]*u9[:,None,:]); off+=.5*s; errs.append(z)
    errs.append(ephi)
    lam=np.stack([L[:,0]*(1+L[:,0]),-hi_quad(L[:,0],H[:,0]),L[:,1]*(1+L[:,1]),-hi_quad(L[:,1],H[:,1])],1)
    lc=np.stack([C[:,0]*(1+C[:,0]),-C[:,0]*(1-C[:,0]),C[:,1]*(1+C[:,1]),-C[:,1]*(1-C[:,1])],1); dl=np.abs(lc-lam)
    d=lambda k:np.abs(k*k-.25); DA=np.maximum(d(L[:,0]),d(H[:,0]))+np.maximum(d(L[:,1]),d(H[:,1])); Dc=d(C[:,0])+d(C[:,1])
    errs[0]=errs[0]+mu*(dl[:,0]+dl[:,1])+2*C[:,0]*h[:,0]; errs[1]=errs[1]+mu*(dl[:,2]+dl[:,3])+2*C[:,1]*h[:,1]
    i=np.arange(4); M[:,i,i]-=mu[:,None]*lam
    return np.clip(np.linalg.eigvalsh(M),0,None).sum(1)-mu/4-off+err+DA,np.stack(errs,1)
def run(tyA,tyB,target,tmax):
    t0=time.time(); pi=np.pi; g=np.linspace(0,1,11); ga=np.linspace(0,pi,5); o=np.array([0,0.])
    ax=[g,g,ga if tyA=='r' else o,ga if tyB=='r' else o,ga if tyA==tyB=='r' else o]
    B=np.array([list(c) for c in itertools.product(*[list(zip(a[:-1],a[1:])) for a in ax])]); L,H=B[:,:,0],B[:,:,1]
    k=feasible(L,H); L,H=L[k],H[k]; mu=None; total=dep=0; worst=-9; mm=0
    while len(L):
        n=len(L); total+=n; cand=[np.full(n,m) for m in MUS] if (mu is None or dep%6==0) else [mu*.75,mu,mu*1.33]
        best=np.full(n,9e9); bm=np.zeros(n); be=None
        for m in cand:
            v,e=bound(L,H,m,tyA,tyB); w=v<best; be=e if be is None else np.where(w[:,None],e,be); bm=np.where(w,m,bm); best=np.where(w,v,best)
        bad=best>target
        if (~bad).any(): worst=max(worst,best[~bad].max()); mm=max(mm,bm[~bad].max())
        L,H,mu,be=L[bad],H[bad],bm[bad],be[bad]
        if not len(L): break
        d=be.argmax(1); r=np.arange(len(L)); mid=(L[r,d]+H[r,d])/2; L1,H1,L2,H2=L.copy(),H.copy(),L.copy(),H.copy(); H1[r,d]=mid; L2[r,d]=mid
        L=np.vstack([L1,L2]); H=np.vstack([H1,H2]); mu=np.concatenate([mu,mu]); k=feasible(L,H); L,H,mu=L[k],H[k],mu[k]; dep+=1
        if time.time()-t0>tmax or len(L)>3e6: print("  TIMEOUT",tyA,tyB,"target",target,"open",len(L),"evaluated",total,flush=True); return False
    print("  closed (%s,%s) target %.3f: boxes %d depth %d worst %.4f max mu %.1f %.0fs"%(tyA,tyB,target,total,dep,worst,mm,time.time()-t0),flush=True); return True
if __name__=="__main__":
    tg=float(sys.argv[1]); tm=float(sys.argv[2])
    print("TAILSUM target",tg,all([run(a,b,tg,tm) for a,b in (('p','p'),('p','m'),('m','m'),('p','r'),('m','r'),('r','r'))]))
