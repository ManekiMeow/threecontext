"""COMPUTER-ASSISTED LEMMA TAIL2 (3 parameters).  Same setting and notation as bb_tail.py.
Claim(tau, target): D_AB >= tau  ==>  D_AC <= target   (hence by symmetry also D_BC <= target).
For the sign operator W_A of P_A P_C P_A - 1/4 on A_R and mu >= 0:  D_AC <= tr(W_A - mu Lam)_+ - mu/4 - tr(W_A)/4.
W_A = +1, or a reflection with top vector cos(t/2) u9 + e^{i ph} sin(t/2) u8 (ph removed by the block-phase symmetry of Lam).
(W_A = -1 gives D_AC <= 1/2.)  Box bound: centre value with Lam replaced by a diagonal lower bound, plus
h_t + sqrt2 sqrt(hb8^2 + hb9^2)."""
import os,sys,time,itertools
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
import bb_tail
from bb_tail import hi_quad,feasible
def bound1(L,H,mu,ref):
    C=(L+H)/2; h=(H-L)/2; n=len(L)
    bl=np.arccos(np.clip(H[:,:2],0,1))/2; bh=np.arccos(np.clip(L[:,:2],0,1))/2; b=(bl+bh)/2; hb=(bh-bl)/2; cp,cm=np.cos(b),np.sin(b); z=0*cp[:,0]
    u8=np.stack([cp[:,0],cm[:,0],z,z],1); u9=np.stack([z,z,cp[:,1],cm[:,1]],1)
    if ref:
        t=C[:,2]; top=np.cos(t/2)[:,None]*u9+np.sin(t/2)[:,None]*u8; bot=np.cos(t/2)[:,None]*u8-np.sin(t/2)[:,None]*u9
        M=top[:,:,None]*top[:,None,:]-bot[:,:,None]*bot[:,None,:]; off=0.; et=h[:,2]
    else: M=u8[:,:,None]*u8[:,None,:]+u9[:,:,None]*u9[:,None,:]; off=.5; et=z
    lam=np.stack([L[:,0]*(1+L[:,0]),-hi_quad(L[:,0],H[:,0]),L[:,1]*(1+L[:,1]),-hi_quad(L[:,1],H[:,1])],1)
    lc=np.stack([C[:,0]*(1+C[:,0]),-C[:,0]*(1-C[:,0]),C[:,1]*(1+C[:,1]),-C[:,1]*(1-C[:,1])],1); dl=np.abs(lc-lam)
    e8,e9=np.sqrt(2)*hb[:,0],np.sqrt(2)*hb[:,1]; i=np.arange(4); M[:,i,i]-=mu[:,None]*lam
    v=np.clip(np.linalg.eigvalsh(M),0,None).sum(1)-mu/4-off+et+np.sqrt(2)*np.sqrt((hb**2).sum(1))
    return v,np.stack([e8+mu*(dl[:,0]+dl[:,1]),e9+mu*(dl[:,2]+dl[:,3]),et],1)
MUS=np.concatenate([[0.],np.geomspace(.1,60,26)])
def run(tau,target,ref,tmax=60):
    bb_tail.TAU=tau; t0=time.time(); ax=[np.linspace(0,1,21),np.linspace(.5,1,11),np.linspace(0,np.pi,13) if ref else np.array([0,0.])]
    B=np.array([list(c) for c in itertools.product(*[list(zip(a[:-1],a[1:])) for a in ax])]); L,H=B[:,:,0],B[:,:,1]; tot=0; worst=-9; dep=0
    k=feasible(L,H); L,H=L[k],H[k]
    while len(L):
        best=np.full(len(L),9e9); be=None; tot+=len(L)
        for m in MUS:
            v,e=bound1(L,H,np.full(len(L),m),ref); b=v<best; be=e if be is None else np.where(b[:,None],e,be); best=np.where(b,v,best)
        bad=best>target
        if (~bad).any(): worst=max(worst,best[~bad].max())
        L,H,be=L[bad],H[bad],be[bad]
        if not len(L): break
        d=be.argmax(1); r=np.arange(len(L)); mid=(L[r,d]+H[r,d])/2; L1,H1,L2,H2=L.copy(),H.copy(),L.copy(),H.copy(); H1[r,d]=mid; L2[r,d]=mid
        L=np.vstack([L1,L2]); H=np.vstack([H1,H2]); k=feasible(L,H); L,H=L[k],H[k]; dep+=1
        if time.time()-t0>tmax: print("  TIMEOUT open",len(L)); return False
    print("  D_AB>=%.4f => D_AC<=%.4f certified (refl=%s): boxes %d depth %d worst %.4f %.1fs"%(tau,target,ref,tot,dep,worst,time.time()-t0)); return True
if __name__=="__main__":
    for tau,tg in ((.75,.58),(2/3,.70),(7/12,.75)):
        print("tau=%.4f target=%.4f:"%(tau,tg),run(tau,tg,False,20) and run(tau,tg,True,25),flush=True)
    print("negative control (tau=.75, target=.54, true frontier about .56):",run(.75,.54,True,8))
