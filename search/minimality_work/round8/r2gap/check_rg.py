"""round8/r2gap: numerical checks of the reformulations RG-SYM, RG-LIN, RG-RELAX, RG-E, RG-STAR, RG-AB (exact AB coupling)
on synthetic subspace models (builder copied from round7/rank56/check_str.py: C psi + n_t trine planes + N_1..N_m + R1,
complex, constraint tr(P_L P_B P_C) = -1/8 solved by Gauss-Newton; NOT realizations; no realization with r = 2 is known).
All identities are checked against direct computations with the full projectors Pi_A, Pi_B, Pi_C in dimension d."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
rng=np.random.default_rng(11); r3=np.sqrt(3)/2
q=lambda M:np.linalg.qr(M)[0]; P=lambda Q:Q@Q.conj().T; H=lambda M:M.conj().T
tn=lambda M:np.abs(np.linalg.eigvalsh((M+H(M))/2)).sum()
def model(e,n1,k,scale):
    n=2*e+n1; I=np.eye(n,dtype=complex); m,ph,R1=I[:,:e],I[:,e:2*e],I[:,2*e:]
    bN,cN=m/2+r3*ph,m/2-r3*ph; Ls=np.hstack([ph,R1]); sh=[(e+n1,2),(n1,2),(n1,k)]; sz=[2*a*b for a,b in sh]
    def unp(v):
        out=[];i=0
        for (a,b),s in zip(sh,sz): w=v[i:i+s]; out.append((w[:a*b]+1j*w[a*b:]).reshape(a,b)); i+=s
        X,Y,Z=out; return m,Ls@q(X),R1@q(Y),R1@q(Z),bN,cN,ph,R1
    def f(v):
        m_,L,B1,C1,bN_,cN_,ph_,R1_=unp(v); return np.trace(H(L)@P(np.hstack([bN_,B1]))@P(np.hstack([cN_,C1]))@L)+1/8
    for att in range(200):
        v=rng.normal(size=sum(sz)); v[:sz[0]]*=scale
        for it in range(80):
            F=f(v); g=np.array([F.real,F.imag])
            if abs(F)<1e-14: break
            J=np.zeros((2,len(v)))
            for i in range(len(v)):
                d=np.zeros(len(v)); d[i]=1e-6; D=(f(v+d)-f(v-d))/2e-6; J[:,i]=D.real,D.imag
            st=-np.linalg.lstsq(J,g,rcond=None)[0]; v=v+st*min(1,1/np.linalg.norm(st))
        if abs(f(v))<1e-13: return n,unp(v)
    raise RuntimeError
err={}; mx=lambda k,v: err.__setitem__(k,max(err.get(k,0),float(v))); epss=[]; psd=[]
for t in range(36):
    e,n1,k=[(1,6,2),(1,7,3),(1,8,4),(2,6,2),(2,7,3),(2,8,4)][t%6]; nT=7-e
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k,[.2,1,3][t%3])
    d=1+2*nT+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; em=I[:,1+2*nT:]; a=I[:,1:1+nT]; pt=I[:,1+nT:1+2*nT]
    U1=em@m; LL=em@L; B1f=em@B1; C1f=em@C1; phf=em@ph; bf=em@bN; cf=em@cN; R1f=em@R1
    SA=np.hstack([psi,a,U1,LL]); SB=np.hstack([psi,a/2+r3*pt,bf,B1f]); SC=np.hstack([psi,a/2-r3*pt,cf,C1f])
    PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi); E=PA+PB+PC-1.5*np.eye(d)-1.5*PP
    Gam=H(phf)@LL; Jm=P(R1f)@LL; G=H(Gam)@Gam; eps=np.trace(G).real; epss.append(eps); N=Jm@H(Jm)
    AR=np.hstack([U1,LL]); BR=np.hstack([bf,B1f]); CR=np.hstack([cf,C1f])
    # RG-SYM: P_L Pi_Y P_L = P_L Qh_Y P_L, Qh_Y = (3/4) sum phat phat^* + P_Y1
    for Y,Y1 in (("B",B1f),("C",C1f)):
        PiY=PB if Y=="B" else PC
        mx("RG-SYM P_L Pi_%s P_L = P_L Qh P_L"%Y,np.abs(H(LL)@PiY@LL-H(LL)@(.75*P(phf)+P(Y1))@LL).max())
    # RG-LIN: Theta^B_A on B_R = P_{B_R} P_L P_{B_R} - P_B1/4 ; block form ; ||Y_B||^2 = tr(P_B1 (N - N^2))
    ThBA=H(BR)@(PB@PA@PB-PB/4-.75*PP)@BR
    mx("RG-LIN Theta^B_A = P_BR P_L P_BR - P_B1/4",np.abs(ThBA-H(BR)@(P(LL)-P(B1f)/4)@BR).max())
    YB=r3*H(B1f)@Jm@H(Gam)
    blk=np.block([[.75*Gam@H(Gam),H(YB)],[YB,H(B1f)@N@B1f-np.eye(2)/4]])
    mx("RG-LIN block form of Theta^B_A",np.abs(ThBA-blk).max())
    mx("RG-LIN ||Y_B||_HS^2 = (3/4) tr(P_B1(N-N^2))",abs(np.linalg.norm(YB)**2-.75*np.trace(P(B1f)@(N-N@N)).real))
    DAB=tn(PA@PB@PA-PA/4-.75*PP); DAC=tn(PA@PC@PA-PA/4-.75*PP); DBC=tn(PB@PC@PB-PB/4-.75*PP)
    mx("RG-LIN tr|Theta^B_A| = D_AB",abs(tn(ThBA)-DAB))
    ThCA=H(CR)@(PC@PA@PC-PC/4-.75*PP)@CR
    mx("RG-LIN tr|Theta^C_A| = D_AC + (k-2)/4",abs(tn(ThCA)-DAC-(k-2)/4))
    # RG-RELAX: D_AY = tr|F_Y^* P_L F_Y - (1/4)(0 + 1_{Y1})|, F_B = [ (sqrt3/2) phat , B1 ], F_C = [ -(sqrt3/2) phat , C1 ]
    FB=np.hstack([r3*phf,B1f]); FC=np.hstack([-r3*phf,C1f]); pen=lambda kk:np.diag(np.r_[np.zeros(e),np.ones(kk)])/4
    mx("RG-RELAX D_AB formula",abs(tn(H(FB)@P(LL)@FB-pen(2))-DAB)); mx("RG-RELAX D_AC formula",abs(tn(H(FC)@P(LL)@FC-pen(k))-(k-2)/4-DAC))
    mx("RG-RELAX constraint Re tr(P_L P_B1 P_C1) + (3/8) eps = -1/8",abs(np.trace(H(LL)@P(B1f)@P(C1f)@LL)+.375*eps+1/8))
    # RG-E: Theta^X_Y + Theta^X_Z = E_X ; P_{A_R} E P_{A_R} = 0 + P_L E P_L ; tr E_X^2 <= tr(P_{X_R} E^2) = 1/4, 1/4, (x-9)/4
    for nm,XR,Pi1,Pi2,lim in (("A",AR,PB,PC,.25),("B",BR,PA,PC,.25),("C",CR,PA,PB,(k-1)/4)):
        Th=lambda Pi:H(XR)@(P(XR)@Pi@P(XR)-P(XR)/4)@XR
        EX=H(XR)@E@XR; mx("RG-E Theta^%s sum = E_%s"%(nm,nm),np.abs(Th(Pi1)+Th(Pi2)-EX).max())
        mx("RG-E tr(P_XR E^2) - %.2f"%lim,abs(np.trace(H(XR)@E@E@XR).real-lim)); psd.append(np.trace(H(XR)@E@E@XR).real-np.trace(EX@EX).real)
    EA=H(AR)@E@AR; mx("RG-E E_A = 0 + E_L (u-row zero)",np.abs(EA[:e,:]).max())
    # RG-STAR: (3/4) G + Delta_LL^2 <= 3/4 + E_L - G_L on L
    EL=H(LL)@E@LL; GL=H(LL)@E@E@LL; DLL=H(LL)@(PB-PC)@LL
    psd.append(np.linalg.eigvalsh(.75*np.eye(2)+EL-GL-.75*G-DLL@DLL).min())
    mx("RG-STAR Delta_Lu Delta_uL = (3/4) G",np.abs(H(LL)@(PB-PC)@U1@H(U1)@(PB-PC)@LL-.75*G).max())
    # RG-AB: tr|[[0,X],[X*,4X*X]]| = 2 sum sigma sqrt(1+4 sigma^2) and D_AB <= D*_AB + 2 sum sigma sqrt(1 + 4 sigma^2)
    X=r3/2*Gam; sg=np.linalg.svd(X,compute_uv=False)
    mx("RG-AB exact trace norm of the coupling block",abs(tn(np.block([[np.zeros((e,e)),X],[H(X),4*H(X)@X]]))-2*(sg*np.sqrt(1+4*sg**2)).sum()))
    psd.append(tn(H(LL)@P(B1f)@LL-np.eye(2)/4)+2*(sg*np.sqrt(1+4*sg**2)).sum()-DAB)
print("36 synthetic models (m = 1, 2; dim C_1 = 2, 3, 4): eps in [%.4f, %.4f]"%(min(epss),max(epss)))
for k_,v in err.items(): print("  max |%s| = %.1e"%(k_,v))
print("  inequalities (compression tr E_X^2 <= tr P E^2, RG-STAR psd, RG-AB loss): min slack = %.2e (must be >= -1e-12)"%min(psd))
# omega lemma: max_w f(w) + c sqrt(1-w^2) <= (f1+fm)/2 + sqrt(((f1-fm)/2)^2 + c^2) for convex f (f = tr(M0 + w M1)_+ + a w)
worst=9
for t in range(20000):
    M0=rng.normal(size=(4,4)); M0=M0+M0.T; M1=rng.normal(size=(4,4)); M1=M1+M1.T; aa=rng.normal(); c=abs(rng.normal())
    f=lambda w:np.clip(np.linalg.eigvalsh(M0+w*M1),0,None).sum()+aa*w
    ws=np.linspace(-1,1,401); lhs=max(f(w)+c*np.sqrt(max(0,1-w*w)) for w in ws)
    rhs=(f(1)+f(-1))/2+np.sqrt(((f(1)-f(-1))/2)**2+c*c); worst=min(worst,rhs-lhs)
print("omega lemma, 20000 random convex instances (grid 401): min(rhs - lhs) = %.2e (must be >= 0)"%worst)
