"""Referee: (1) bulk random test of the tail lemmas on exact tails: k8,k9 and Q = (1-s)Q0 + s Q1 (Q0 = projector on m8,m9, Q1 a random projector or
contraction), s fixed by the linear constraint tr(Lam Q) = -1/4 (every such Q is a compression of a projector P_C);
(2) the error terms of the box bound: half trace norm of the change of W_A; (3) RK2-56 (d) on a grid; (4) RK2-POLAR (ii): the eigenvalue 3/4."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
rng=np.random.default_rng(8)
def trn(M,X):   # sum |eig(X^T M X) - 1/4| for batches of 4x2 real X
    G=np.einsum('nia,nij,njb->nab',X,M,X); t=(G[:,0,0]+G[:,1,1]).real/2; r=np.hypot((G[:,0,0]-G[:,1,1]).real/2,abs(G[:,0,1])); return abs(t+r-.25)+abs(t-r-.25)
tot=0; m3=msum=0; m2=dict.fromkeys((.75,2/3,7/12),0.); viol=0
for rep in range(60):
    n=40000; k=np.sort(np.where(rng.random((n,2))<.5,rng.random((n,2)),1-rng.random((n,2))**2*.6),1); k=k[(k*(1-k)).sum(1)>=.25]; n=len(k); b=np.arccos(k)/2; c,s=np.cos(b),np.sin(b); z=np.zeros(n)
    A=np.stack([np.stack([c[:,0],z],1),np.stack([s[:,0],z],1),np.stack([z,c[:,1]],1),np.stack([z,s[:,1]],1)],1); B=A*np.array([1,-1,1,-1])[None,:,None]
    lam=np.stack([k[:,0]*(1+k[:,0]),-k[:,0]*(1-k[:,0]),k[:,1]*(1+k[:,1]),-k[:,1]*(1-k[:,1])],1)
    X=rng.normal(size=(n,4,4))+1j*rng.normal(size=(n,4,4))*(rep%2); V=np.linalg.qr(X)[0]; w=rng.random((n,4)); w=np.where(rng.random((n,1))<.7,(w>rng.random((n,1))).astype(float),w)
    Q1=np.einsum('nik,nk,njk->nij',V,w,V.conj()); Q0=np.diag([0,1.,0,1]); t0=lam[:,1]+lam[:,3]; t1=np.einsum('ni,nii->n',lam,Q1).real; sc=(-.25-t0)/np.where(abs(t1-t0)<1e-12,1,t1-t0); ok=(sc>=0)&(sc<=1)
    Q=(1-sc)[:,None,None]*Q0+sc[:,None,None]*Q1; Q,A,B,k,lam=Q[ok],A[ok],B[ok],k[ok],lam[ok]; viol=max(viol,abs(np.einsum('ni,nii->n',lam,Q).real+.25).max())
    dab=abs(k*k-.25).sum(1); dac,dbc=trn(Q,A),trn(Q,B); tot+=len(k); m3=max(m3,np.minimum(np.minimum(dab,dac),dbc).max()); msum=max(msum,(dab+dac+dbc).max())
    for t in m2: m2[t]=max(m2[t],np.maximum(dac,dbc)[dab>=t].max(initial=0))
print("(1) %d random exact tails (constraint error %.1e): max min(D) = %.4f (< 0.54), max sum = %.4f (<= 1.86), max D_AC, D_BC given D_AB >= tau: %s"%(tot,viol,m3,msum,{round(t,4):round(v,4) for t,v in m2.items()}))
n=200000; b=rng.uniform(0,np.pi/4,(n,2)); T,ph=rng.uniform(0,np.pi,(2,n)); sz=rng.choice([1e-3,.03,.3,1.],n); db=rng.uniform(-1,1,(n,2))*sz[:,None]*.5; dt=rng.uniform(-1,1,n)*sz; dp=rng.uniform(-1,1,n)*sz
def W(b,T,ph):
    z=0*T; u8=np.stack([np.cos(b[:,0]),np.sin(b[:,0]),z,z],1); u9=np.stack([z,z,np.cos(b[:,1]),np.sin(b[:,1])],1); a=np.cos(T/2)[:,None]*u9+(np.exp(1j*ph)*np.sin(T/2))[:,None]*u8
    PA=np.einsum('ni,nj->nij',u8,u8)+np.einsum('ni,nj->nij',u9,u9); return 2*np.einsum('ni,nj->nij',a,a.conj())-PA,PA
W1,P1=W(b+db,T+dt,ph+dp); W0,P0=W(b,T,ph); hf=lambda M:np.clip(np.linalg.eigvalsh(M),0,None).sum(1)
lo,hi=np.minimum(T,T+dt),np.maximum(T,T+dt); sm=np.where((lo<=np.pi/2)&(hi>=np.pi/2),1,np.maximum(abs(np.sin(lo)),abs(np.sin(hi)))); e0=np.sqrt(2)*np.hypot(db[:,0],db[:,1])
print("(2) half trace norm of the change / bound, max ratio: reflection %.4f, projector %.4f (must be <= 1)"%((hf(W1-W0)/(e0+abs(dt)+sm*abs(dp))).max(),(hf(P1-P0)/e0).max()))
g=np.linspace(0,1,2001); x,y=np.meshgrid(g,g); D=abs(x*x-.25)+abs(y*y-.25); q=(x-.5)**2+(y-.5)**2; print("(3) min of (k8-1/2)^2+(k9-1/2)^2 over D >= 7/12: %.4f (claimed 0.1114), sigma_BC <= %.4f (claimed < 0.139)"%(q[D>=7/12].min(),.25-q[D>=7/12].min()))
err=0
for _ in range(200):   # class K with rho_K^* H rho_b = -3/4 outside K and sum c rho = 0
    m=int(rng.integers(1,6)); c=rng.dirichlet(np.ones(10)); K=np.arange(10)<m; cK=c[K].sum(); H=np.diag(rng.choice([-1,1],2)*rng.uniform(.05,.8,2)); rK=rng.normal(size=2)+1j*rng.normal(size=2)
    zK=(rK.conj()@H@rK).real; tK=.75*(1-cK)/cK
    if zK*tK<=0: continue
    rK*=np.sqrt(tK/zK); v=H@rK; n0=np.array([-v[1].conj(),v[0].conj()]); n0/=np.linalg.norm(n0); base=v*(-.75/np.vdot(v,v)); co=rng.normal(size=10-m)+1j*rng.normal(size=10-m)
    r=np.zeros((10,2),complex); r[K]=rK; r[~K]=base+co[:,None]*n0; res=c@r; r[9]-=n0*np.vdot(n0,res)/c[9]
    if abs(c@r).max()>1e-9: continue
    s=np.sqrt(c); Y=np.outer(s,s)*(r.conj()@H@r.T); x=K-cK; err=max(err,abs(Y@(s*x)-.75*s*x).max(),abs(Y@s).max(),abs(r[0].conj()@H@r[m:].T+.75).max())
print("(4) RK2-POLAR (ii): Y (s x) = (3/4) s x on planted classes, max error %.1e"%err)
