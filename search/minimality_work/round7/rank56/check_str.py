"""Checks of R56-STR (structure of the tail for r = 2, n_t = 7 - m, m = 1, 2), R56-RED (reduction to TAIL3<=), R56-BLOCK and
the loss bounds of R56-SMALL, on synthetic subspace models (builder of round6/rank2/check_56.py: C psi + n_t trine planes +
N_1..N_m + R1, complex, constraint tr(P_L P_B P_C) = -1/8 solved by Gauss-Newton; NOT realizations).
Checked per model: rank E|S_A = 2, number of common trine planes = 7 - m;  Gamma^*Gamma + J^*J = 1_L;  eps = sum_u ||Pi_A phat_u||^2
= tr Gamma^*Gamma;  tr(P_L P_B1 P_C1) = -1/8 - (3/8) eps (imaginary part 0);  P_B1 Pi_C = P_B1 P_C1;  block forms of Y_B^A, Y_C^A
on A_R = U_1 + L;  tr|Y_B^A|, tr|Y_C^A| (full 9-dim) = trace norms of the blocks;  tr|Y_C^B| = tr|P_B1 P_C1 P_B1 - 1/4|;
loss bounds D_AC <= D*_AC + 2||X||_1, D_AB <= D*_AB + 2||X||_1 + (3/4) eps;  BLOCK lemma on random matrices."""
import numpy as np
rng=np.random.default_rng(7); r3=np.sqrt(3)/2
q=lambda M:np.linalg.qr(M)[0]; P=lambda Q:Q@Q.conj().T
tn=lambda M:np.abs(np.linalg.eigvalsh((M+M.conj().T)/2)).sum()
def model(e,n1,k):
    n=2*e+n1; I=np.eye(n,dtype=complex); m,ph,R1=I[:,:e],I[:,e:2*e],I[:,2*e:]
    bN,cN=m/2+r3*ph,m/2-r3*ph; Ls=np.hstack([ph,R1]); sh=[(e+n1,2),(n1,2),(n1,k)]; sz=[2*a*b for a,b in sh]
    def unp(v):
        out=[];i=0
        for (a,b),s in zip(sh,sz): w=v[i:i+s]; out.append((w[:a*b]+1j*w[a*b:]).reshape(a,b)); i+=s
        X,Y,Z=out; L=Ls@q(X); B1=R1@q(Y); C1=R1@q(Z); return m,L,B1,C1,bN,cN,ph,R1
    def f(v):
        m_,L,B1,C1,bN_,cN_,ph_,R1_=unp(v); B=np.hstack([bN_,B1]); C=np.hstack([cN_,C1]); return np.trace(L.conj().T@P(B)@P(C)@L)+1/8
    for att in range(200):
        v=rng.normal(size=sum(sz))*np.r_[np.ones(sz[0])*rng.uniform(.3,3),np.ones(sz[1]+sz[2])]
        for it in range(80):
            F=f(v); g=np.array([F.real,F.imag])
            if abs(F)<1e-14: break
            J=np.zeros((2,len(v)))
            for i in range(len(v)):
                d=np.zeros(len(v)); d[i]=1e-6; D=(f(v+d)-f(v-d))/2e-6; J[:,i]=D.real,D.imag
            st=-np.linalg.lstsq(J,g,rcond=None)[0]; v=v+st*min(1,1/np.linalg.norm(st))
        if abs(f(v))<1e-13: return n,unp(v)
    raise RuntimeError
err={}; mx=lambda k,v: err.__setitem__(k,max(err.get(k,0),float(v))); epss=[]; slack=[]
for t in range(30):
    e,n1,k=[(1,6,2),(1,7,3),(1,8,4),(2,6,2),(2,7,3),(2,8,4)][t%6]; nT=7-e
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k)
    d=1+2*nT+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; em=I[:,1+2*nT:]; a=I[:,1:1+nT]; pt=I[:,1+nT:1+2*nT]
    U1=em@m; LL=em@L; B1f=em@B1; C1f=em@C1; phf=em@ph
    SA=np.hstack([psi,a,U1,LL]); SB=np.hstack([psi,a/2+r3*pt,em@bN,B1f]); SC=np.hstack([psi,a/2-r3*pt,em@cN,C1f])
    PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi); E=PA+PB+PC-1.5*np.eye(d)-1.5*PP
    mx("triple tr(PA PB PC)",abs(np.trace(PA@PB@PC)))
    rk=np.linalg.matrix_rank(E@SA,tol=1e-8); U=np.hstack([a,U1])
    pu=np.hstack([(PB-PC)@U[:,i:i+1] for i in range(7)])/r3       # phat_u for the ONB u of U
    nt=int((np.linalg.norm(PA@pu,axis=0)<1e-10).sum())
    if rk!=2 or nt!=nT: print("model",t,"rank",rk,"nt",nt)
    Gam=phf.conj().T@LL                       # e x 2 : (Gamma l)_k = <phat_k|l>
    Jm=P(em@np.eye(n)[:,2*e:])@LL             # P_R1 l
    mx("Gamma*Gamma+J*J-1",np.abs(Gam.conj().T@Gam+Jm.conj().T@Jm-np.eye(2)).max())
    eps=np.trace(Gam.conj().T@Gam).real; mx("eps vs sum||Pi_A phat||^2",abs(eps-(np.linalg.norm(PA@pu,axis=0)**2).sum())); epss.append(eps)
    t1=np.trace(LL.conj().T@P(B1f)@P(C1f)@LL); mx("tr(PL PB1 PC1)+1/8+3eps/8",abs(t1+1/8+3*eps/8))
    mx("P_B1 Pi_C - P_B1 P_C1",np.abs(P(B1f)@PC-P(B1f)@P(C1f)).max())
    X=r3/2*Gam                                 # (sqrt3/4) Gamma
    AR=np.hstack([U1,LL]); YB=AR.conj().T@PB@AR-np.eye(e+2)/4; YC=AR.conj().T@PC@AR-np.eye(e+2)/4
    HBs=LL.conj().T@P(B1f)@LL-np.eye(2)/4; HC=LL.conj().T@PC@LL-np.eye(2)/4
    blkB=np.block([[np.zeros((e,e)),X],[X.conj().T,4*X.conj().T@X+HBs]]); blkC=np.block([[np.zeros((e,e)),-X],[-X.conj().T,HC]])
    mx("Y_B^A block form",np.abs(YB-blkB).max()); mx("Y_C^A block form",np.abs(YC-blkC).max())
    mx("LL block of Y_C^A = 4X*X + P_L P_C1 P_L - 1/4",np.abs(HC-(4*X.conj().T@X+LL.conj().T@P(C1f)@LL-np.eye(2)/4)).max())
    YBf=PA@PB@PA-PA/4-.75*PP; YCf=PA@PC@PA-PA/4-.75*PP; YCB=PB@PC@PB-PB/4-.75*PP
    DAB,DAC,DBC=tn(YBf),tn(YCf),tn(YCB)
    mx("tr|Y_B^A| - tn(block)",abs(DAB-tn(blkB))); mx("tr|Y_C^A| - tn(block)",abs(DAC-tn(blkC)))
    mx("tr|Y_C^B| - tr|PB1 PC1 PB1 - 1/4|",abs(DBC-tn(B1f.conj().T@P(C1f)@B1f-np.eye(2)/4)))
    DsAB,DsAC=tn(HBs),tn(HC); x1=np.linalg.svd(X,compute_uv=False).sum()
    slack.append(min(DsAC+2*x1-DAC, DsAB+2*x1+.75*eps-DAB, DAC-DsAC))
    mx("x1 <= (sqrt3/4) sqrt(rank eps)",max(0,x1-r3/2*np.sqrt(min(e,2)*eps)))
print("30 synthetic models (m = 1, 2; dim C_1 = 2, 3, 4): eps in [%.4f, %.4f]"%(min(epss),max(epss)))
for k_,v in err.items(): print("  max |%s| = %.1e"%(k_,v))
print("  loss bounds and pinching D_AC >= D*_AC: min slack = %.2e (must be >= 0)"%min(slack))
# BLOCK lemma: tr|[[0,X],[X*,H]]| <= tr|H| + 2||X P_s||_1 + 2 tr(X P_b |H|^-1 P_b X*), any split of the eigenvectors of H
worst=9
for t in range(20000):
    mm,nn=rng.integers(1,4),rng.integers(1,4); X=rng.normal(size=(mm,nn))+1j*rng.normal(size=(mm,nn)); X*=rng.uniform(0,1)
    H=rng.normal(size=(nn,nn))+1j*rng.normal(size=(nn,nn)); H=(H+H.conj().T)/2*rng.uniform(.01,2)
    w,V=np.linalg.eigh(H); s=rng.random(nn)<.5; Xs=X@V[:,s]; Xb=X@V[:,~s]
    rhs=np.abs(w).sum()+2*np.linalg.svd(Xs,compute_uv=False).sum()+2*np.trace(Xb@np.diag(1/np.abs(w[~s]))@Xb.conj().T).real
    lhs=tn(np.block([[np.zeros((mm,mm)),X],[X.conj().T,H]])); worst=min(worst,rhs-lhs)
print("BLOCK lemma, 20000 random cases: min(rhs - lhs) = %.2e (must be >= 0)"%worst)
