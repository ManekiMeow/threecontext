"""COMPUTER-ASSISTED LEMMA TAIL3 (branch and bound with explicit error bounds).
Claim: A_R, B_R of dimension 2, C_R of any dimension, Re tr(P_A P_B P_C) = -1/8, and D_AB := |k8^2-1/4| + |k9^2-1/4| >= 7/12
(k8 <= k9 the principal cosines of A_R, B_R).  Then D_AC + D_BC < 7/6 (D_AC = tr|P_A P_C P_A - 1/4| on A_R, same for B).
Method.  Q = P_C (0 <= Q <= 1), Lam = P_A P_B + P_B P_A, tr(Lam Q) = -1/4.  D_AC = tr(W_A(P_A Q P_A - 1/4)) with W_A = sign
operator on A_R: a reflection (eigenvalues +1,-1), +1 or -1.  For every mu >= 0
     D_AC + D_BC <= tr(W_A + W_B - mu Lam)_+ - mu/4 - (tr W_A + tr W_B)/4.                                        (*)
On span(A_R,B_R), in the ONB (p8,m8,p9,m9), Lam = diag(k8(1+k8), -k8(1-k8), k9(1+k9), -k9(1-k9)), A_R = span(u8,u9),
u_j = cos(b_j) p_j + sin(b_j) m_j, v_j = cos(b_j) p_j - sin(b_j) m_j, k_j = cos(2 b_j).  (Cosine 1 or 0: limits, same formula.)
Reflections: W_A has top vector cos(tA/2) u9 + e^{i ph} sin(tA/2) u8, W_B top vector cos(tB/2) v9 + sin(tB/2) v8 (the common
phase of (u8,v8) is a symmetry of Lam); complex conjugation reduces ph to [0,pi].
Box bound: W's at the box centre, Lam replaced by a diagonal lower bound on the box (tr(.)_+ is monotone), plus
     hA + hB + sin_max(tA) hph + 2 sqrt2 sqrt(hb8^2 + hb9^2)      (half trace norms of the traceless changes of W_A, W_B).
(W = +1: same with no angle terms and offset -1/2.  W = -1 cannot occur: it gives D <= 1/2 < 7/12; it is handled in the text.)
Boxes with sigma_AB = 1/4 - (k8-1/2)^2 - (k9-1/2)^2 < 0 or D_AB < 7/12 everywhere are infeasible (3.53(a)) and dropped."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
TARGET=7/6-1e-3; TAU=7/12
def hi_quad(lo,hi):      # max of k(1-k) on [lo,hi]
    return np.where((lo<=.5)&(hi>=.5),.25,np.maximum(lo*(1-lo),hi*(1-hi)))
def feasible(L,H):
    d=lambda k:np.abs(k*k-.25)
    Dmax=np.maximum(d(L[:,0]),d(H[:,0]))+np.maximum(d(L[:,1]),d(H[:,1]))
    near=lambda lo,hi:np.where(lo>.5,lo-.5,np.where(hi<.5,.5-hi,0.0))
    smin=near(L[:,0],H[:,0])**2+near(L[:,1],H[:,1])**2
    return (Dmax>=TAU-1e-12)&(smin<=.25+1e-12)&(L[:,0]<=H[:,1])
def bound(L,H,mu,refA,refB):
    C=(L+H)/2; h=(H-L)/2; n=len(L)
    bl=np.arccos(np.clip(H[:,:2],0,1))/2; bh=np.arccos(np.clip(L[:,:2],0,1))/2; b=(bl+bh)/2; hb=(bh-bl)/2
    cp,cm=np.cos(b),np.sin(b)
    M=np.zeros((n,4,4),dtype=complex); off=0.; err=2*np.sqrt(2)*np.sqrt((hb**2).sum(1))
    errs=[2*np.sqrt(2)*hb[:,0],2*np.sqrt(2)*hb[:,1]]
    for ref,t,ph,sg,ia in ((refA,2,4,1,0),(refB,3,None,-1,1)):
        u8=np.stack([cp[:,0],sg*cm[:,0],0*b[:,0],0*b[:,0]],1); u9=np.stack([0*b[:,0],0*b[:,0],cp[:,1],sg*cm[:,1]],1)
        if ref:
            th=C[:,t]; f=np.exp(1j*C[:,ph]) if ph is not None else np.ones(n)
            top=np.cos(th/2)[:,None]*u9+(f*np.sin(th/2))[:,None]*u8; bot=(f*np.cos(th/2))[:,None]*u8-np.sin(th/2)[:,None]*u9
            M+=top[:,:,None]*top[:,None,:].conj()-bot[:,:,None]*bot[:,None,:].conj()
            err=err+h[:,t]; errs.append(h[:,t])
            if ph is not None:
                sm=np.where((L[:,t]<=np.pi/2)&(H[:,t]>=np.pi/2),1.,np.maximum(np.sin(L[:,t]),np.sin(H[:,t])))
                e=sm*h[:,ph]; err=err+e; ephi=e
        else:
            M+=u8[:,:,None]*u8[:,None,:]+u9[:,:,None]*u9[:,None,:]; off+=.5; errs.append(0*err)
            if ph is not None: ephi=0*err
    errs.append(ephi)
    lam=np.stack([L[:,0]*(1+L[:,0]),-hi_quad(L[:,0],H[:,0]),L[:,1]*(1+L[:,1]),-hi_quad(L[:,1],H[:,1])],1)
    c=C; lc=np.stack([c[:,0]*(1+c[:,0]),-c[:,0]*(1-c[:,0]),c[:,1]*(1+c[:,1]),-c[:,1]*(1-c[:,1])],1); dl=np.abs(lc-lam)
    errs[0]=errs[0]+mu*(dl[:,0]+dl[:,1]); errs[1]=errs[1]+mu*(dl[:,2]+dl[:,3])
    i=np.arange(4); M[:,i,i]-=mu[:,None]*lam
    ev=np.linalg.eigvalsh(M)
    return np.clip(ev,0,None).sum(1)-mu/4-off+err,np.stack(errs,1)
MUS=np.concatenate([[0.],np.geomspace(.15,60,22)])
def run(refA,refB,tmax=100):
    t0=time.time(); pi=np.pi
    g8=np.linspace(0,1,11); g9=np.linspace(.6,1,7); ga=np.linspace(0,pi,5)
    angA=ga if refA else np.array([0,0.]); angB=ga if refB else np.array([0,0.]); angp=ga if (refA and refB) else np.array([0,0.])
    ax=[g8,g9,angA,angB,angp]
    cells=[list(zip(a[:-1],a[1:])) for a in ax]
    import itertools
    B=np.array([[c for c in cc] for cc in itertools.product(*cells)]); L,H=B[:,:,0],B[:,:,1]
    k=feasible(L,H); L,H=L[k],H[k]; mu=None; total=0; depth=0; worst=-9
    while len(L):
        n=len(L); total+=n
        cand=[np.full(n,m) for m in MUS] if (mu is None or depth%6==0) else [mu*.75,mu,mu*1.33]
        best=np.full(n,9e9); bm=np.zeros(n); be=None
        for m in cand:
            v,e=bound(L,H,m,refA,refB); better=v<best
            be=e if be is None else np.where(better[:,None],e,be); bm=np.where(better,m,bm); best=np.where(better,v,best)
        bad=best>TARGET
        if (~bad).any(): worst=max(worst,best[~bad].max())
        L,H,mu,be=L[bad],H[bad],bm[bad],be[bad]
        if not len(L): break
        d=be.argmax(1); r=np.arange(len(L)); mid=(L[r,d]+H[r,d])/2
        L1,H1,L2,H2=L.copy(),H.copy(),L.copy(),H.copy(); H1[r,d]=mid; L2[r,d]=mid
        L=np.vstack([L1,L2]); H=np.vstack([H1,H2]); mu=np.concatenate([mu,mu]); k=feasible(L,H); L,H,mu=L[k],H[k],mu[k]; depth+=1
        if depth%4==0: print("  depth",depth,"open boxes",len(L),"evaluated",total,"t=%.0fs"%(time.time()-t0),flush=True)
        if time.time()-t0>tmax: print("TIMEOUT refA,refB",refA,refB,"open",len(L)); return False
    print("PROVED types (refl A,refl B)=(%s,%s): D_AC+D_BC <= %.6f < 7/6 on all boxes; boxes evaluated %d, depth %d, %.0fs"%(refA,refB,worst,total,depth,time.time()-t0)); return True
if __name__=="__main__":
    which=sys.argv[1] if len(sys.argv)>1 else "easy"
    if which=="easy": print(run(False,False,40),run(True,False,60))
    else: print(run(True,True,float(sys.argv[2]) if len(sys.argv)>2 else 105))
