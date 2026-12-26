"""round9/r2close: numerical check of LEMMA TF (tilt-free dual bound) and of the AB bound PHI_AB on synthetic tilted
subspace models (builder of round8/r2gap/check_rg.py = round7/rank56/check_str.py: C psi + n_t trine planes + N_1..N_m + R1,
complex, constraint tr(P_L P_B P_C) = -1/8; NOT realizations: no realization with r = 2 is known).
Checks, with the TRUE sign operators W_C = sign(Theta_AC) on A_R = U_1 + L, W_B = sign(Theta_BC) on B_1, and mu in a grid:
 (h) of Prop 3.112; pinching step; TF1: D_AC + D_BC <= F0 - (3/4) mu eps + (sqrt3/2) sqrt(eps tr(1 - W_LL^2));
 TF2: <= F0 + tr(1 - W_LL^2)/(4 mu);  PHI_AB: D_AB <= min(th + 3eps/4, 2 sum(h_i + 3eps/4)^+ - h1 - h2 - 3eps/4) + (sqrt3/2)sqrt(m eps)."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
seed=int(sys.argv[1]) if len(sys.argv)>1 else 5; NM=int(sys.argv[2]) if len(sys.argv)>2 else 24
rng=np.random.default_rng(seed); r3=np.sqrt(3)/2
q=lambda M:np.linalg.qr(M)[0]; P=lambda Q:Q@Q.conj().T; H=lambda M:M.conj().T
herm=lambda M:(M+H(M))/2
tn=lambda M:np.abs(np.linalg.eigvalsh(herm(M))).sum()
def pos(M): ev=np.linalg.eigvalsh(herm(M)); return ev[ev>0].sum()
def sgn(M):
    ev,U=np.linalg.eigh(herm(M)); s=np.where(ev>=0,1.,-1.); return (U*s)@H(U)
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
mus=[0.05,0.2,0.5,1,2,5,20,100]
slack={}; mn=lambda k,v: slack.__setitem__(k,min(slack.get(k,9),float(v))); epss=[]; typ={}
for t in range(NM):
    e,n1,k=[(1,6,2),(1,7,3),(1,8,4),(2,6,2),(2,7,3),(2,8,4)][t%6]; nT=7-e
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k,[.2,.6,1,3][t%4])
    d=1+2*nT+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; em=I[:,1+2*nT:]; a=I[:,1:1+nT]; pt=I[:,1+nT:1+2*nT]
    U1=em@m; LL=em@L; B1f=em@B1; C1f=em@C1; phf=em@ph; bf=em@bN; cf=em@cN; R1f=em@R1
    SA=np.hstack([psi,a,U1,LL]); SB=np.hstack([psi,a/2+r3*pt,bf,B1f]); SC=np.hstack([psi,a/2-r3*pt,cf,C1f])
    PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi)
    Gam=H(phf)@LL; Jm=P(R1f)@LL; G=H(Gam)@Gam; eps=np.trace(G).real; epss.append(eps)
    DAB=tn(PA@PB@PA-PA/4-.75*PP); DAC=tn(PA@PC@PA-PA/4-.75*PP); DBC=tn(PB@PC@PB-PB/4-.75*PP)
    AR=np.hstack([U1,LL]); ThAC=H(AR)@(PA@PC@PA-PA/4)@AR; WC=sgn(ThAC); WLL=WC[e:,e:]   # in the basis of L (columns of LL)
    ThBC=H(B1f)@PB@PC@PB@B1f-np.eye(2)/4; WBs=sgn(ThBC); WB=B1f@WBs@H(B1f)
    WLLv=LL@WLL@H(LL); LamV=P(LL)@P(B1f)+P(B1f)@P(LL); trW=np.trace(WLL).real; trB=np.trace(WBs).real
    a2=np.trace(np.eye(2)-WLL@WLL).real; typ[(e,int(round(np.trace(WC).real)))]=typ.get((e,int(round(np.trace(WC).real))),0)+1
    Lam1=Jm@H(Jm)@P(B1f)+P(B1f)@Jm@H(Jm)
    for mu in mus:
        F0=pos(WLLv+WB-mu*LamV)-mu/4-trW/4-trB/4
        h=pos(Jm@WLL@H(Jm)+WB-mu*Lam1)-mu*(1+3*eps)/4+np.trace(WLL@(.75*G-np.eye(2)/4)).real \
          +r3*np.linalg.svd(Gam@np.real_if_close(np.linalg.cholesky(np.eye(2)-WLL@WLL+1e-15*np.eye(2))),compute_uv=False).sum()-trB/4
        mn("(h) of Prop 3.112: bound - (D_AC+D_BC)",h-(DAC+DBC))
        mn("pinching: tr(M)_+ - tr(P_R1 M P_R1)_+ - tr(P_ph M P_ph)_+",pos(WLLv+WB-mu*LamV)-pos(Jm@WLL@H(Jm)+WB-mu*Lam1)-pos(Gam@WLL@H(Gam)))
        b1=F0-.75*mu*eps+r3*np.sqrt(eps*max(a2,0)); b2=F0+a2/(4*mu)
        mn("TF1: F0 - (3/4)mu eps + (sqrt3/2)sqrt(eps a2) - (D_AC+D_BC)",b1-(DAC+DBC)); mn("TF2 - TF1",b2-b1)
    hB=np.sort(np.linalg.eigvalsh(herm(H(LL)@P(B1f)@LL)))[::-1]-.25; th=np.abs(hB).sum()
    phi=min(th+.75*eps,2*np.maximum(hB+.75*eps,0).sum()-hB.sum()-.75*eps)+r3*np.sqrt(e*eps)
    mn("PHI_AB - D_AB",phi-DAB); mn("R2G-AB bound - D_AB",th+np.sqrt(.75*eps*(e+.75*eps))-DAB)
print("%d synthetic models (m = 1, 2; dim C_1 = 2, 3, 4): eps in [%.4f, %.4f]; (m, tr W_C) counts %s"%(NM,min(epss),max(epss),typ))
for k_,v in slack.items(): print("  min slack %-70s = %.3e"%(k_,v))
