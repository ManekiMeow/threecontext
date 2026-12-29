"""Checks of RK2-56 and of the identity part of RK2-POLAR.
Models with r = 2 and n_t = 7 - e (e = 1, 2): full space C psi + 7-e trine planes + N_1..N_e + R_1 (builder as in opt_nt.py, complex),
the constraint tr(P_L P_B P_C) = -1/8 solved by Gauss-Newton.  Checked: tr(Pi_A Pi_B Pi_C) = 0; E = 0 on U (dim 7), rank E|S_A = 2;
multiplicity of 1/2 in (B',C') >= 7; kappa := P_U Pi_B P_L has rank e; ||Pi_A phat_w||^2 = (16/3)||kappa^* w||^2;
Y_B + Y_C = P_L E P_L; the slack identity of Theorem 3.53(a) for (B,C) and (3/4) sum_w ||Pi_A phat_w||^2 <= sigma_BC."""
import numpy as np
rng=np.random.default_rng(5); r3=np.sqrt(3)/2
cr=lambda a,b:(rng.normal(size=(a,b))+1j*rng.normal(size=(a,b)))
q=lambda M:np.linalg.qr(M)[0]
def model(e,n1,k):
    n=2*e+n1; I=np.eye(n,dtype=complex); m,ph,R1=I[:,:e],I[:,e:2*e],I[:,2*e:]
    bN,cN=m/2+r3*ph,m/2-r3*ph; Ls=np.hstack([ph,R1])
    sh=[(e+n1,2),(n1,2),(n1,k)]; sz=[2*a*b for a,b in sh]
    def unp(v):
        out=[];i=0
        for (a,b),s in zip(sh,sz): w=v[i:i+s]; out.append((w[:a*b]+1j*w[a*b:]).reshape(a,b)); i+=s
        X,Y,Z=out; L=Ls@q(X); return m,L,np.hstack([bN,R1@q(Y)]),np.hstack([cN,R1@q(Z)])
    def f(v):
        m_,L,B,C=unp(v); return (np.trace(L.conj().T@B@(B.conj().T@C)@(C.conj().T@L))+1/8)
    for att in range(200):
        v=rng.normal(size=sum(sz))
        for it in range(60):
            F=f(v); g=np.array([F.real,F.imag])
            if abs(F)<1e-14: break
            J=np.zeros((2,len(v)))
            for i in range(len(v)):
                d=np.zeros(len(v)); d[i]=1e-6; D=(f(v+d)-f(v-d))/2e-6; J[:,i]=D.real,D.imag
            st=-np.linalg.lstsq(J,g,rcond=None)[0]; v=v+st*min(1,1/np.linalg.norm(st))
        if abs(f(v))<1e-13: return n,unp(v)
    raise RuntimeError
P=lambda Q:Q@Q.conj().T
err=dict.fromkeys(["triple","kerE","kap","sumY","slack","polar"],0.); minslack=9; mult=9; ranks=set(); nt=set(); tt=[]
for t in range(24):
    e,n1,k=[(1,4,2),(1,5,3),(1,6,4),(2,4,2),(2,5,3),(2,6,4)][t%6]; nT=7-e; n,(m,L,B,C)=model(e,n1,k)
    d=1+2*nT+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; em=I[:,1+2*nT:]
    a=I[:,1:1+nT]; pt=I[:,1+nT:1+2*nT]
    U=np.hstack([a,em@m]); ph=np.hstack([pt,em[:,e:2*e]]); LL=em@L
    SA=np.hstack([psi,U,LL]); SB=np.hstack([psi,a/2+r3*pt,em@B]); SC=np.hstack([psi,a/2-r3*pt,em@C])
    PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi); E=PA+PB+PC-1.5*np.eye(d)-1.5*PP
    err["triple"]=max(err["triple"],abs(np.trace(PA@PB@PC))); err["kerE"]=max(err["kerE"],np.linalg.norm(E@U)); ranks.add(np.linalg.matrix_rank(E@SA,tol=1e-8))
    kap=U.conj().T@PB@LL; tw=np.array([np.linalg.norm(PA@ph[:,i])**2 for i in range(7)]); nt.add((e,int((tw<1e-12).sum())))
    err["kap"]=max(err["kap"],abs(tw-16/3*(abs(kap)**2).sum(1)).max())
    YB,YC=[PA@X@PA-PA/4-.75*PP for X in (PB,PC)]; err["sumY"]=max(err["sumY"],np.linalg.norm(YB+YC-P(LL)@E@P(LL)))
    b_,c_=SB[:,1:],SC[:,1:]; u,s,vh=np.linalg.svd(b_.conj().T@c_); s=np.clip(s[:9],0,1); mult=min(mult,int((abs(s-.5)<1e-9).sum()))
    sig=(s*(1-s)).sum()-2; lhs=0
    for j in range(9):
        x,y=b_@u[:,j],c_@vh[j].conj(); p=(x+y)/np.linalg.norm(x+y); mm=(x-y)/np.linalg.norm(x-y)
        lhs+=s[j]*(1-s[j])*(1-np.vdot(mm,PA@mm).real)+s[j]*(1+s[j])*np.vdot(p,PA@p).real
    err["slack"]=max(err["slack"],abs(lhs-sig)); minslack=min(minslack,sig-.75*tw.sum()); tt.append(tw.sum())
    # polar identity for the pair (B,C): arbitrary ONB g of S_B, Y_C = sum over the two non-half cosines
    g=SB@q(cr(10,10)); g=g*np.exp(-1j*np.angle(psi.conj().T@g)); sg=(psi.conj().T@g).real.ravel(); idx=np.argsort(abs(s-.5))[-2:]
    rho=np.stack([(b_@u[:,j]).conj()@g/sg for j in idx]); H=np.diag(s[idx]**2-.25); Y=PB@PC@PB-PB/4-.75*PP
    err["polar"]=max(err["polar"],np.linalg.norm((g.conj().T@Y@g)/np.outer(sg,sg)-rho.conj().T@H@rho)/np.linalg.norm(rho)**2)
print("24 models: rank E|S_A",ranks,"(e, number of common trine planes)",nt,"min mult of 1/2 in (B',C')",mult)
print("max errors",{k:"%.1e"%v for k,v in err.items()},"; min(sigma_BC - (3/4) sum_w |Pi_A phat_w|^2) = %.4f; sum_w in [%.3f, %.3f]"%(minslack,min(tt),max(tt)))
