"""Referee checks, part 1.  (A) test realizations of round3/verify-d20/rlz.py (base, extra incl. degenerate, split):
RK2-HALF for all three choices of X; edge/row/column identities of RK2-ID (entry 2 (e)-(g)) in the form valid for every rank;
RK2-DUAL (D-edge identity, tr|Y_X| >= (3/4) sum V s s' for random V >= 0 on D_X with ||V|| = 1, LP bound, 1 - def by brute force).
(B) own synthetic models with 7-e common trine planes and e near-trine planes (e = 0: RK2-ID, RK2-RED; e = 1,2: RK2-56)."""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20'); sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import linprog
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
rng=np.random.default_rng(3)
P=lambda Q:Q@Q.conj().T
def orth(M,tol=1e-9):
    u,s,_=np.linalg.svd(M,full_matrices=False); return u[:,s>tol]
def ker_in(Q,M,tol=1e-8):
    if Q.shape[1]==0: return Q
    _,s,vh=np.linalg.svd(M@Q,full_matrices=True); r=int((s>tol).sum()); return Q@vh[r:].conj().T
def half(X,Y): 
    s=np.linalg.svd(X.conj().T@Y,compute_uv=False); return int((abs(s-.5)<1e-7).sum())
E=dict.fromkeys(["half_planes","edge","row","col","Dedge","dualV","LPdef"],0.); minmult=99; mindual=9; nd=0; tight=[]; halfcases=0; kd=[]
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); V=R.V; G=V.conj().T@V; adj=np.abs(G)>1e-9; psi=R.psi/np.linalg.norm(R.psi); s=(psi.conj()@V).real; d=len(psi); PP=np.outer(psi,psi.conj())
    Pi=[P(orth(V[:,R.I[k]])) for k in range(3)]; Em=sum(Pi)-1.5*np.eye(d)-1.5*PP; pr=[orth(Q-PP) for Q in Pi]
    for x in range(3):
        y,z=[k for k in range(3) if k!=x]; K=ker_in(pr[x],Em); kd.append(K.shape[1]); minmult=min(minmult,half(pr[y],pr[z])-K.shape[1]); halfcases+=K.shape[1]>0
        for i in range(min(3,K.shape[1])):
            w=K[:,i]; p=(Pi[y]-Pi[z])@w; Nw=np.stack([w,p*2/np.sqrt(3)],1); yv=Nw@[.5,np.sqrt(3)/2]; zv=Nw@[.5,-np.sqrt(3)/2]
            E["half_planes"]=max(E["half_planes"],abs(Pi[y]@Nw-np.outer(yv,yv.conj())@Nw).max(),abs(Pi[z]@Nw-np.outer(zv,zv.conj())@Nw).max(),abs(Nw.conj().T@Nw-np.eye(2)).max())
        # general-rank row/column identities for A = context x: L = A' - ker E, zeta = P_L g
        PL=P(pr[x])-P(K); A=[a for a in R.I[x] if s[a]>1e-9]
        for X in (y,z):
            Xs=[b for b in R.I[X] if s[b]>1e-9]
            for a in A[:12]:
                Nb=[b for b in R.I[X] if adj[a,b]]; ph={b:2*PL@(Em@V[:,b]) for b in Nb}; za=PL@V[:,a]
                for b in Nb: E["edge"]=max(E["edge"],abs(G[a,b]-3*s[a]*s[b]-np.vdot(za,ph[b])))
                f=sum(s[b]**2 for b in Nb); E["row"]=max(E["row"],abs(3*s[a]**2*(1-3*f)-(2*np.vdot(V[:,a],Em@(Pi[X]@V[:,a]))-sum(abs(np.vdot(ph[b],za))**2 for b in Nb))))
            for b in Xs[:12]:
                N=[a for a in R.I[x] if adj[a,b]]; phb=2*PL@(Em@V[:,b]); f=sum(s[a]**2 for a in N)
                E["col"]=max(E["col"],abs(3*s[b]**2*(1-3*f)-(2*np.vdot(V[:,b],Em@(PL@V[:,b]))-sum(abs(np.vdot(PL@V[:,a],phb))**2 for a in N))))
            # DUAL with W = context x
            W=R.I[x]
            if len(W)>16 or s[W].min()<1e-9: continue
            Y=Pi[x]@Pi[X]@Pi[x]-Pi[x]/4-.75*PP; tr=abs(np.linalg.eigvalsh(Y)).sum(); M=V[:,W].conj().T@Y@V[:,W]; Nm=adj[np.ix_(W,R.I[X])].astype(int); D=(Nm@Nm.T==0); np.fill_diagonal(D,False)
            sW=s[W]; E["Dedge"]=max(E["Dedge"],abs((M+.75*np.outer(sW,sW))*D).max()); nd+=1
            ed=[(i,j) for i in range(len(W)) for j in range(i) if D[i,j]]
            if not ed: continue
            for _ in range(30):
                Vm=np.zeros(D.shape)
                for i,j in ed: Vm[i,j]=Vm[j,i]=rng.random()**rng.choice([1,6])
                Vm/=np.linalg.norm(Vm,2); mindual=min(mindual,tr-.75*sW@Vm@sW)
            Am=np.zeros((len(W),len(ed)))
            for k,(i,j) in enumerate(ed): Am[i,k]=Am[j,k]=1
            lp=-linprog(-2*np.ones(len(ed)),A_ub=Am,b_ub=sW**2).fun; mindual=min(mindual,tr-.75*lp); tight.append((round(tr-.75*lp,5),len(W),len(R.I[X])))
            if len(W)<=12:
                nb=[sum(1<<j for j in range(len(W)) if D[i,j]) for i in range(len(W))]; best=0.
                for S in range(1,1<<len(W)):
                    n_=0;c_=0.
                    for i in range(len(W)):
                        if S>>i&1: n_|=nb[i];c_+=sW[i]**2
                    if n_&S: continue
                    best=max(best,c_-sum(sW[i]**2 for i in range(len(W)) if n_>>i&1))
                E["LPdef"]=max(E["LPdef"],abs(lp-(1-best)))
print("(A) realizations: errors",{k:"%.1e"%v for k,v in E.items()},"\n    RK2-HALF: min(mult - dim K) =",minmult,"over all contexts;",halfcases,"contexts with K != 0, dims",sorted(set(kd)),
      "\n    DUAL: %d ordered pairs, %d with D-edges; min(tr|Y| - bound) = %.2e; tightest"%(nd,len(tight),mindual),sorted(tight)[:3])
r3=np.sqrt(3)/2; cr=lambda a,b:rng.normal(size=(a,b))+1j*rng.normal(size=(a,b)); qr=lambda M:np.linalg.qr(M)[0]
def model(e,n1,k):
    """C psi + (7-e) trine planes + e near-trine planes N_i = span(m_i,ph_i) + R1; A_R = <m_i> + L, L in <ph_i> + R1"""
    n=2*e+n1; I=np.eye(n,dtype=complex); m,ph,R1=I[:,:e],I[:,e:2*e],I[:,2*e:]
    sh=[(e+n1,2),(n1,2),(n1,k)]; m0=sum(a*b for a,b in sh)
    def un(w):
        z=w[:m0]+1j*w[m0:]; i=0; o=[]
        for a,b in sh: o.append(qr(z[i:i+a*b].reshape(a,b))); i+=a*b
        return np.hstack([ph,R1])@o[0],np.hstack([m/2+r3*ph,R1@o[1]]),np.hstack([m/2-r3*ph,R1@o[2]])
    def f(w): L,B,C=un(w); t=np.trace((L.conj().T@B)@(B.conj().T@C)@(C.conj().T@L))+.125; return np.array([t.real,t.imag])
    while True:
        w=rng.normal(size=2*m0)
        for _ in range(40):
            F=f(w)
            if abs(F).max()<1e-14: break
            J=np.stack([(f(w+h)-f(w-h))/2e-6 for h in 1e-6*np.eye(len(w))],1); st=-np.linalg.lstsq(J,F,rcond=None)[0]; w=w+st*min(1,.7/np.linalg.norm(st))
        if abs(f(w)).max()<1e-13: return (n,m,ph)+un(w)
def full(e,n1,k):
    n,m,ph,L,B,C=model(e,n1,k); t=7-e; d=1+2*t+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; a=I[:,1:1+t]; b=I[:,1+t:1+2*t]; J=I[:,1+2*t:]
    U0,_=np.linalg.qr(cr(d,d)); f=lambda *c:U0@np.hstack(c)
    return U0@psi,f(psi,a,J@m,J@L),f(psi,a/2+r3*b,J@B),f(psi,a/2-r3*b,J@C)
er={}
def up(k,v): er[k]=max(er.get(k,0),float(v))
ms=9; mu=99; evs=[]
for t in range(45):
    e=t%3; n1,k=[(4,2),(5,3),(6,4),(4,2),(6,3)][t%5]; psi,SA,SB,SC=full(e,n1,k); d=len(psi); PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi); Em=PA+PB+PC-1.5*np.eye(d)-1.5*PP
    Ap,Bp,Cp=[orth(Q-PP) for Q in (PA,PB,PC)]; U=ker_in(Ap,Em); PU=P(U); PL=P(Ap)-PU; up("triple",abs(np.trace(PA@PB@PC))); assert U.shape[1]==7
    U0=ker_in(U,PA@(PB-PC)); nt=U0.shape[1]; assert nt==7-e
    YB,YC=[PA@Q@PA-PA/4-.75*PP for Q in (PB,PC)]; up("YB+YC",abs(YB+YC-PL@Em@PL).max()); up("PU YB PU",abs(PU@YB@PU).max())
    kap=PU@PB@PL; up("kapC",abs(kap+PU@PC@PL).max()); assert np.linalg.matrix_rank(kap,tol=1e-8)==e
    pu=(PB-PC)@U; tw=np.linalg.norm(PA@pu,axis=0)**2/.75; up("16/3",abs(tw-16/3*np.linalg.norm(kap.conj().T@U,axis=0)**2).max())
    sv=np.linalg.svd(Bp.conj().T@Cp,compute_uv=False); mu=min(mu,int((abs(sv-.5)<1e-8).sum())); rest=sorted(sv,key=lambda q:-abs(q-.5))[:2]; sig=.25-sum((q-.5)**2 for q in rest); up("4|kap|^2",abs(4*np.linalg.norm(kap)**2-.75*tw.sum())); ms=min(ms,sig-.75*tw.sum())
    if e==0:
        Tr=orth(np.hstack([psi,U0,(PB-PC)@U0])); PR=np.eye(d)-P(Tr)
        for Q in (PA,PB,PC): up("R reduces",abs(PR@Q-Q@PR).max())
        up("L in R",abs(PR@PL-PL).max())
        for Q in (PB,PC): up("Gram",abs(PA@Q@PA-PP-PU/4-PL@Q@PL).max())
        T=PL@PB@PC@PL; up("trT",abs(np.trace(T)+.125)); up("G",abs(PL@Em@Em@PL-PL/4-T-T.conj().T).max()); lb=orth(PL); ev=np.linalg.eigvalsh(lb.conj().T@(T+T.conj().T)@lb); evs+=list(ev)
        up("no T3 (min norm)",0); assert min(np.linalg.norm(PB@(2*Em-np.eye(d))@PL),np.linalg.norm(PC@(2*Em-np.eye(d))@PL))>.1
        up("JY",abs(2*PL@Em@PB@PL-PL@PB@PL-2*T.conj().T).max()); up("JZ",abs(2*PL@Em@PC@PL-PL@PC@PL-2*T).max())
        th=SB@cr(SB.shape[1],1); th=PR@th; up("colreal",abs((th.conj().T@(Em@PL-PL@Em)@th-th.conj().T@(PC@PL-PL@PC)@th)[0,0]))
        g=SA@qr(cr(10,10)); g=g*np.exp(-1j*np.angle(psi.conj().T@g)); sg=(psi.conj().T@g).real.ravel(); ze=PL@g
        up("frame",max(abs(ze@ze.conj().T-PL).max(),abs(ze@sg).max(),abs(4*np.linalg.norm(Em@g,axis=0)**2-np.einsum('ij,ij->j',ze.conj(),4*PL@Em@Em@PL@ze)).max()))
        for Q in (PB,PC): up("Gram ev",abs(g.conj().T@Q@g-(np.outer(sg,sg)+(np.eye(10)-np.outer(sg,sg)-ze.conj().T@ze)/4+ze.conj().T@Q@ze)).max())
        D=lambda q:sum(abs(np.sort(np.linalg.eigvalsh(q))[[0,1,-2,-1]]))  # trace norm of Y equals the tail number
        rb=SB.shape[1]; up("rB<=2",max(0,np.linalg.matrix_rank(Em@SB,tol=1e-8)-2)); up("rC<=x-8",max(0,np.linalg.matrix_rank(Em@SC,tol=1e-8)-(SC.shape[1]-8)))
        Ar,Br,Cr=[orth(PR@Q) for Q in (SA,SB,SC)]
        for X_,Y_,Yo in ((Ar,Br,YB),(Ar,Cr,YC),(Br,Cr,PB@PC@PB-PB/4-.75*PP)): up("tr|Y| = tail number",abs(abs(np.linalg.eigvalsh(Yo)).sum()-abs(np.linalg.eigvalsh(X_.conj().T@P(Y_)@X_)-.25).sum()))
print("(B) 45 synthetic complex models (n_t = 7, 6, 5): errors",{k:"%.1e"%v for k,v in er.items()})
print("    eig(T+T*) in [%.4f, %.4f]; min multiplicity of 1/2 in (B',C') = %d; min sigma_BC - (3/4) sum |Pi_A phat_u|^2 = %.4f"%(min(evs),max(evs),mu,ms))
