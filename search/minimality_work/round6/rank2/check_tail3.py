"""Independent checks of RK2-TAIL3 / bb_tail.py.
(1) actual tails (random subspaces, triple constraint solved): inequality (*) with the true sign operators W_A, W_B computed
    directly in C^n (no parametrisation), for several mu; and the largest D_AC+D_BC found by optimisation with D_AB >= 7/12.
(2) parametrisation: for the same tails, extract (k8,k9,tA,tB,ph) and compare the 4x4 model value with the direct value.
(3) box bounds: random boxes, random points inside: bound(box) >= pointwise dual value (dual_bound.ub, separate code)."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
from dual_bound import ub
from bb_tail import bound
from synth_rk2 import build_general, orth
rng=np.random.default_rng(12)
P=lambda Q:Q@Q.conj().T
def signop(Q,H):
    w,V=np.linalg.eigh(Q.conj().T@H@Q); s=np.where(w>=0,1.,-1.); T=Q@V; return (T*s)@T.conj().T,s,T
worst=9;parerr=0;n=0
for t in range(60):
    nn,k=[(4,2),(5,2),(6,2),(5,3),(6,3),(6,4)][t%6]
    M=build_general(nn,k,rng,real=(t%2==0)); PR=M['Rb']@M['Rb'].conj().T
    A,B,C=orth(PR@M['SA']),orth(PR@M['SB']),orth(PR@M['SC']); I=np.eye(len(PR))
    WA,sA,TA=signop(A,P(C)-I/4); WB,sB,TB=signop(B,P(C)-I/4); L=P(A)@P(B)+P(B)@P(A)
    assert abs(np.trace(L@P(C))+.25)<1e-10
    lhs=np.trace(WA@(P(C)-I/4)).real+np.trace(WB@(P(C)-I/4)).real
    U,s,Vh=np.linalg.svd(A.conj().T@B); u=A@U; v=B@Vh.conj().T      # index 0 = k9, 1 = k8
    for mu in (0,.5,1,2,5,20):
        ev=np.linalg.eigvalsh(WA+WB-mu*L); rhs=np.clip(ev,0,None).sum()-mu/4-(sA.sum()+sB.sum())/4; worst=min(worst,rhs-lhs)
        if sorted(sA)==[-1,1] and sorted(sB)==[-1,1]:
            a=TA[:,sA>0][:,0]; b=TB[:,sB>0][:,0]
            a9,a8=np.vdot(u[:,0],a),np.vdot(u[:,1],a); b9,b8=np.vdot(v[:,0],b),np.vdot(v[:,1],b)
            tA=2*np.arctan2(abs(a8),abs(a9)); tB=2*np.arctan2(abs(b8),abs(b9)); ph=np.angle(a8/a9)-np.angle(b8/b9)
            val=ub(np.array([s[1]]),np.array([s[0]]),np.array([tA]),np.array([tB]),np.array([ph]),np.array([float(mu)]))[0]
            parerr=max(parerr,abs(val-rhs)); n+=1
print("(1) min(rhs-lhs) of (*) over 60 tails x 6 mu: %.4f (must be >= 0); (2) parametrisation err %.1e (%d cases)"%(worst,parerr,n))
gap=9
for t in range(4000):
    refA,refB=[(True,True),(True,False),(False,False)][t%3]
    c=np.array([rng.uniform(0,1),rng.uniform(.6,1),*rng.uniform(0,np.pi,3)]); h=rng.uniform(0,.12,5)*rng.uniform(0,1)
    lo=np.maximum(c-h,[0,.6,0,0,0]); hi=np.minimum(c+h,[1,1,np.pi,np.pi,np.pi]); mu=np.array([rng.choice([0,.3,1,3,10,30])*1.0])
    if not refA: lo[2]=hi[2]=0
    if not refB: lo[3]=hi[3]=0
    if not(refA and refB): lo[4]=hi[4]=0
    bd=bound(lo[None],hi[None],mu,refA,refB)[0][0]
    x=lo+(hi-lo)*np.where(rng.random((6,5))<.5,rng.random((6,5)),rng.integers(0,2,(6,5)))
    pv=ub(x[:,0],x[:,1],x[:,2],x[:,3],x[:,4],mu*np.ones(6),refA,refB); gap=min(gap,(bd-pv).min())
print("(3) min(box bound - pointwise dual value) over 4000 boxes x 6 points: %.2e (must be >= 0)"%gap)
def D(X,Y): return np.abs(np.linalg.svd(X.conj().T@Y,compute_uv=False)[:2]**2-.25).sum()
best=(0,)
for rep in range(14):
    nn,k=[(4,2),(5,3),(6,4)][rep%3]; dims=[2,2,k]
    def unp(v):
        out=[];i=0
        for d in dims: out.append(np.linalg.qr(v[i:i+nn*d].reshape(nn,d))[0]); i+=nn*d
        return out
    def tr(v): A,B,C=unp(v); return np.trace((A.T@B)@(B.T@C)@(C.T@A))+1/8
    f=lambda v:-(D(unp(v)[0],unp(v)[2])+D(unp(v)[1],unp(v)[2]))
    r=minimize(f,rng.normal(size=nn*sum(dims)),constraints=[{'type':'eq','fun':tr},{'type':'ineq','fun':lambda v:D(unp(v)[0],unp(v)[1])-7/12}],method='SLSQP',options={'maxiter':250})
    if abs(tr(r.x))<1e-7 and D(unp(r.x)[0],unp(r.x)[1])>7/12-1e-6 and -r.fun>best[0]: best=(-r.fun,k)
print("(1b) best D_AC+D_BC found on true tails with D_AB>=7/12:",best," (claimed < 7/6 = 1.1667)")
