"""Valid control for bb_tail.py (reflection-reflection type).  The pointwise dual value at p* = (0.162,0.781,pi,pi,0.195) is about 0.9975
(dual_guid2.py, separate code).  Restricted to a small box around p*, the box search must NOT close for a target below it, at any
refinement reached, and must close for a target above it."""
import numpy as np, itertools, bb_tail
from bb_tail import bound, feasible, MUS
from dual_bound import ub
p=np.array([0.162,0.781,np.pi,np.pi,0.195]); lo=np.maximum(p-[.01,.01,.05,.05,.05],0); hi=np.minimum(p+[.01,.01,.05,.05,.05],[1,1,np.pi,np.pi,np.pi])
g=np.exp(np.linspace(-3,7,4001)); o=np.ones(len(g)); v=ub(p[0]*o,p[1]*o,p[2]*o,p[3]*o,p[4]*o,g).min(); print("pointwise dual at p*: %.5f; D_AB = %.5f, sigma = %.5f"%(v,abs(p[0]**2-.25)+abs(p[1]**2-.25),.25-(p[0]-.5)**2-(p[1]-.5)**2))
for tg in (v-.005,v+.03):
    L,H=lo[None].copy(),hi[None].copy(); dep=0
    while len(L) and dep<34 and len(L)<150000:
        best=np.full(len(L),9e9); be=None
        for m in MUS:
            b,e=bound(L,H,np.full(len(L),m),True,True); w=b<best; be=e if be is None else np.where(w[:,None],e,be); best=np.where(w,b,best)
        bad=best>tg; L,H,be=L[bad],H[bad],be[bad]
        if not len(L): break
        r=np.arange(len(L)); d=be.argmax(1); mid=(L[r,d]+H[r,d])/2; L1,H1,L2,H2=L.copy(),H.copy(),L.copy(),H.copy(); H1[r,d]=mid; L2[r,d]=mid
        L=np.vstack([L1,L2]); H=np.vstack([H1,H2]); k=feasible(L,H); L,H=L[k],H[k]; dep+=1
    ins=((L<=p+1e-15)&(H>=p-1e-15)).all(1).sum() if len(L) else 0
    print("target %.4f: open boxes %d at depth %d, open boxes containing p*: %d -> %s"%(tg,len(L),dep,ins,"closed" if not len(L) else "not closed"))
