"""Referee session 2. (1) C8-KAPPA: explicit exact d=21 tail (rational squares) with equality for Y only -> 'iff d=20' false for one context;
random tails d=20,21,22; full 1+16+dim R model: Lemma 1.4-type invariants (T1),(T2), nu,kappa, Pi_X Pi_A Pi_X (C8-TS), omega = 4|Pi_X E l|^2.
Own construction (Gram matrix of l,y1,y2,z1,z2 -> Cholesky), independent of check_tail.synth."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, sympy as sp
rng=np.random.default_rng(11)
def gram(nY,nZ,tY,tZ,sig):
    # order l,y1,y2,z1,z2
    G=np.eye(5,dtype=complex); 
    def st(i,j,v): G[i,j]=v; G[j,i]=np.conj(v)
    st(0,1,np.sqrt(nY)); st(0,3,np.sqrt(nZ)); st(2,3,tY); st(1,4,tZ); st(2,4,sig)
    return G
def vecs(G,tol=1e-12):
    w,V=np.linalg.eigh(G); 
    if w.min()<-1e-10: return None
    k=w>tol; return (V[:,k]*np.sqrt(w[k])).conj().T   # columns v_i with <v_i|v_j>=G_ij
# (1) exact: nuY=1/2, nuZ=1/4 -> tauY^2=(1/4)/(1/2)=1/2 ; tauZ^2 max=(1/4)/(3/4)=1/3 ; choose tauZ^2=1/12 (half the maximal cosine)
nY,nZ=sp.Rational(1,2),sp.Rational(1,4); tY=sp.sqrt(sp.Rational(1,2)); 
s=sp.symbols('s',real=True)
def Gs(nY,nZ,tY,tZ,sig): 
    return sp.Matrix([[1,sp.sqrt(nY),0,sp.sqrt(nZ),0],[sp.sqrt(nY),1,0,0,tZ],[0,0,1,tY,sig],[sp.sqrt(nZ),0,tY,1,0],[0,tZ,sig,0,1]])
G4=Gs(nY,nZ,tY,0,0)[:4,:4]; print("exact: rank of Gram(l,y1,y2,z1) at tauY^2=(1-nY-nZ)/(1-nY):",G4.rank(),"(3 = z1 in span(l,Y_R))")
# z2 must be orthogonal to l and z1 : z2 = cos w + sin e, w in span(l,y1,y2) orthogonal to l,z1
tZmax=sp.sqrt(sp.Rational(1,3))
# <w|y1>=tZmax>0 (equality case), <w|y2> from z1 = alpha l + beta y1 + tY y2
al,be=sp.symbols('al be'); sol=sp.solve([al+be*sp.sqrt(nY)-sp.sqrt(nZ),al*sp.sqrt(nY)+be],[al,be]); # <l|z1>=sqrt nZ, <y1|z1>=0
sigw=sp.simplify(-(sol[be]*tZmax)/tY)   # 0=<z1|w>=al*0+be*<y1|w>+tY<y2|w>
half=sp.Rational(1,2); G5=Gs(nY,nZ,tY,half*tZmax,half*sigw); 
ev=[sp.nsimplify(x) for x in G5.charpoly().all_coeffs()]; print("exact: full tail Gram matrix rank:",G5.rank(),"-> dim R = 4, d = 21; characteristic polynomial coefficients",ev)
print("   eigenvalues (numeric):",np.linalg.eigvalsh(np.array(G5.evalf(30).tolist(),dtype=float)).round(6))
kY2=4*nZ*tY**2; bY=4*nZ*(1-nY-nZ)/(1-nY); kZ2=4*nY*(half*tZmax)**2; bZ=4*nY*(1-nY-nZ)/(1-nZ)
print("   kappa_Y^2 =",kY2," bound_Y =",bY," equality:",kY2==bY," | kappa_Z^2 =",kZ2," bound_Z =",bZ," equality:",sp.simplify(kZ2-bZ)==0)
# embed it in the full d=21 projector model and verify the structure
def model(R5):
    m=R5.shape[0]; d=17+m; psi=np.zeros(d,complex); psi[0]=1
    a=np.array([1,0]); y=np.array([.5,np.sqrt(3)/2]); z=np.array([.5,-np.sqrt(3)/2])
    def emb(v,j): w=np.zeros(d,complex); w[1+2*j:3+2*j]=v; return w
    def tail(v): w=np.zeros(d,complex); w[17:]=v; return w
    SA=np.column_stack([psi]+[emb(a,j) for j in range(8)]+[tail(R5[:,0])])
    SY=np.column_stack([psi]+[emb(y,j) for j in range(8)]+[tail(R5[:,1]),tail(R5[:,2])]); SZ=np.column_stack([psi]+[emb(z,j) for j in range(8)]+[tail(R5[:,3]),tail(R5[:,4])])
    return d,psi,SA,SY,SZ
W={}
def rec(k,v): W[k]=max(W.get(k,(-np.inf,0))[0],float(v)),W.get(k,(0,0))[1]+1
def test(R5,label):
    d,psi,SA,SY,SZ=model(R5); PA,PY,PZ=[S@S.conj().T for S in (SA,SY,SZ)]; P=np.outer(psi,psi.conj()); I=np.eye(d); E=PA+PY+PZ-1.5*I-1.5*P; l=SA[:,-1]
    for S in (SA,SY,SZ): rec("orthonormal bases",abs(S.conj().T@S-np.eye(S.shape[1])).max())
    rec("tr(ABC) (triangle-free trace, must be 0)",abs(np.trace(PA@PY@PZ)))
    rec("rank E on S_A = 1",abs((np.linalg.svd(E@SA,compute_uv=False)>1e-9).sum()-1)); rec("|El|=1/2",abs(np.linalg.norm(E@l)-.5))
    for (PX,PW,SX,o) in ((PY,PZ,SY,'Y'),(PZ,PY,SZ,'Z')):
        nu=np.linalg.norm(PX@l)**2; nw=np.linalg.norm(PW@l)**2; w=2*PX@PW@l; k2=np.linalg.norm(w)**2; om=4*np.linalg.norm(PX@E@l)**2
        rec("omega = nu + kappa^2",abs(om-nu-k2)); rec("(T2) operator",abs(PA@PX@PA-P-(PA-P-np.outer(l,l.conj()))/4-nu*np.outer(l,l.conj())).max())
        b=4*nw*(1-nu-nw)/(1-nu); rec("kappa^2 - bound (<=0)",k2-b); rec("bound - (1-nu) (<=0)",b-(1-nu)); 
        if label=="d20": rec("d=20: |kappa^2-bound|",abs(k2-b))
        PR=I-P; 
        for j in range(8): 
            e=np.zeros((d,2),complex); e[1+2*j,0]=1; e[2+2*j,1]=1; PR=PR-e@e.conj().T
        XR=PX@PR; v1=PX@l; rec("C8-TS operator Pi_X Pi_A Pi_X",abs(PX@PA@PX-P-(PX-P-XR)/4-np.outer(v1,v1.conj())).max())
        # random orthonormal basis of S_X with positive psi components
        n=SX.shape[1]; Q=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]; g=SX@Q; ph=g.conj().T@psi; g=g*(ph/abs(ph))[None,:]; s=(g.conj().T@psi).real; t=PR@g; nt=np.linalg.norm(t,axis=0); M=g.conj().T@PA@g
        for i in range(n):
            for j in range(i+1,n): rec("TS entry bound (<=0)",abs(M[i,j]-.75*s[i]*s[j])-max(abs(nu-.25),.25)*nt[i]*nt[j])
        ph=2*(E@l).conj()@g; rec("(F) |phi|^2-u_x for arbitrary unit g in S_X: 2|<l|Eg>| <= 2|Eg|",(abs(ph)-2*np.linalg.norm(E@g,axis=0)).max()); rec("sum|phi|^2=omega",abs((abs(ph)**2).sum()-om))
    return
R5=vecs(np.array(G5.evalf(30).tolist(),dtype=complex)); print("explicit tail: dim R =",R5.shape[0]); test(R5,"explicit d21"); print("   explicit d=21 model: residuals",{k:"%.1e"%v[0] for k,v in W.items() if '<=0' not in k})
cnt={3:0,4:0,5:0}
while min(cnt.values())<60:
    nY=rng.uniform(.01,.98); nZ=rng.uniform(.01,1-nY); mY=np.sqrt((1-nY-nZ)/(1-nY)); mZ=np.sqrt((1-nY-nZ)/(1-nZ)); m=rng.integers(3,6)
    if cnt[m]>=60: continue
    if m==3: tY,tZ=mY,mZ
    elif m==4 and rng.random()<.5: tY,tZ=mY,mZ*rng.uniform(.05,.95)
    else: tY,tZ=mY*rng.uniform(.05,.95),mZ*rng.uniform(.05,.95)
    # sigma range: Schur complement
    G=gram(nY,nZ,tY,tZ,0); 
    # components of y2,z2 orthogonal to l,y1,z1
    B=G[np.ix_([0,1,3],[0,1,3])]; bi=np.linalg.pinv(B); gy=G[np.ix_([0,1,3],[2])]; gz=G[np.ix_([0,1,3],[4])]; c0=(gy.conj().T@bi@gz)[0,0]; ry=1-(gy.conj().T@bi@gy)[0,0].real; rz=1-(gz.conj().T@bi@gz)[0,0].real
    if min(ry,rz)<-1e-12: continue
    ry,rz=max(ry,0),max(rz,0)
    e=np.exp(1j*rng.uniform(0,2*np.pi)); sig=c0+(e if m==4 else e*rng.uniform(0,.95) if m==5 else 0)*np.sqrt(ry*rz); G=gram(nY,nZ,tY,tZ,sig); R5=vecs(G,1e-9)
    if R5 is None or R5.shape[0]!=m: continue
    cnt[m]+=1; test(R5,"d%d"%(17+m))
print("random tails:",{17+k:v for k,v in cnt.items()})
for k,v in W.items(): print("  %-62s max %.2e (%d)"%(k,v[0],v[1]))
