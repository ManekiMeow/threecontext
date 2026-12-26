"""round9/r2close: numerical check, on synthetic tilted m = 1 models (builder of check_tf.py), of every step of the reduction used
by r2_bb.cpp (COMPUTER-ASSISTED claim R2C-M1):
 (1) PHI1: D_AB <= max(|h1+3e/4| + sqrt(h2^2+3e/4), |h2| + sqrt((h1+3e/4)^2+3e/4)), h_i = k_i^2 - 1/4, k = cosines of (L,B1);
 (2) EMAX: eps <= (4/3)(k8(1-k8) + k9(1-k9) - 1/4);
 (3) CHORD: with the true W_LL = s ee* + w e'e'* and f(x) := F_0(s ee* + x e'e'*, W_B, mu):
      D_AC + D_BC <= f(w) - (3/4)mu eps + (sqrt3/2)sqrt(eps(1-w^2)) <= f(0) + sqrt(delta^2 + 3eps/4) - (3/4) mu eps,
      delta = max(f(1)-f(0), f(-1)-f(0), 0);
 (4) FRAME: f(x) computed in the canonical 4-dim frame of r2_bb.cpp at parameters (b8,b9,t,phi,t') read off the model and
     brought into the box domain (k8 <= k9, phi in [0,pi], t' real in [0,pi]) equals f(x) computed in the model."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_tf.py')).read().split("mus=[0.05")[0].replace("seed=int(sys.argv[1]) if len(sys.argv)>1 else 5; NM=int(sys.argv[2]) if len(sys.argv)>2 else 24","seed=int(sys.argv[1]); NM=int(sys.argv[2])"))
def canonF(x,s,wv,tyB,mu):   # transcription of F0point of r2_bb.cpp
    b8,b9,t,tB,phi=x; k8,k9=np.cos(2*b8),np.cos(2*b9)
    u8=np.array([np.cos(b8),np.sin(b8),0,0],complex);u9=np.array([0,0,np.cos(b9),np.sin(b9)],complex)
    v8=np.array([np.cos(b8),-np.sin(b8),0,0],complex);v9=np.array([0,0,np.cos(b9),-np.sin(b9)],complex)
    f=np.exp(1j*phi); top=np.cos(t/2)*u9+np.sin(t/2)*f*u8; bot=np.cos(t/2)*f*u8-np.sin(t/2)*u9
    M=s*np.outer(top,top.conj())+wv*np.outer(bot,bot.conj())
    if tyB=='p': M=M+np.outer(v8,v8)+np.outer(v9,v9); trB=2
    else:
        wt=np.cos(tB/2)*v9+np.sin(tB/2)*v8; wb=np.cos(tB/2)*v8-np.sin(tB/2)*v9; M=M+np.outer(wt,wt)-np.outer(wb,wb); trB=0
    M=M-mu*np.diag([k8*(1+k8),-k8*(1-k8),k9*(1+k9),-k9*(1-k9)]); return pos(M)-mu/4-(s+wv)/4-trB/4
mus=[0.3,1,3,10]; slack={}; mn=lambda k,v: slack.__setitem__(k,min(slack.get(k,9),float(v))); frerr=0; cnt={}
for tt in range(NM):
    e,n1,k=[(1,6,2),(1,7,3),(1,8,4)][tt%3]; nT=6
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k,[.2,.6,1,3][tt%4])
    d=1+2*nT+n; I=np.eye(d,dtype=complex); psi=I[:,:1]; em=I[:,1+2*nT:]; a=I[:,1:1+nT]; pt=I[:,1+nT:1+2*nT]
    U1=em@m; LL=em@L; B1f=em@B1; C1f=em@C1; phf=em@ph; bf=em@bN; cf=em@cN
    SA=np.hstack([psi,a,U1,LL]); SB=np.hstack([psi,a/2+r3*pt,bf,B1f]); SC=np.hstack([psi,a/2-r3*pt,cf,C1f])
    PA,PB,PC,PP=P(SA),P(SB),P(SC),P(psi)
    Gam=H(phf)@LL; eps=np.trace(H(Gam)@Gam).real
    DAB=tn(PA@PB@PA-PA/4-.75*PP); DAC=tn(PA@PC@PA-PA/4-.75*PP); DBC=tn(PB@PC@PB-PB/4-.75*PP)
    AR=np.hstack([U1,LL]); WC=sgn(H(AR)@(PA@PC@PA-PA/4)@AR); WLL=herm(WC[1:,1:])
    ThBC=H(B1f)@PB@PC@PB@B1f-np.eye(2)/4; WBs=sgn(ThBC); WB=B1f@WBs@H(B1f); trB=np.trace(WBs).real
    tyB='p' if trB>1.5 else ('r' if abs(trB)<.5 else 'm')
    ev,EV=np.linalg.eigh(WLL); s=1 if ev[1]>1-1e-9 else -1; wo=ev[0] if s==1 else ev[1]; ee=EV[:,1] if s==1 else EV[:,0]; ep=EV[:,0] if s==1 else EV[:,1]
    cnt[(s,tyB)]=cnt.get((s,tyB),0)+1
    # principal frame of (L,B1)
    Us,sv,Vh=np.linalg.svd(H(LL)@B1f); kk=sv; order=np.argsort(kk); k8,k9=kk[order]
    u=[LL@Us[:,order[0]],LL@Us[:,order[1]]]; v=[B1f@H(Vh)[:,order[0]],B1f@H(Vh)[:,order[1]]]
    h1,h2=k9*k9-.25,k8*k8-.25; c2=.75*eps; A_=h1+.75*eps
    phi1=max(abs(A_)+np.sqrt(h2*h2+c2),abs(h2)+np.sqrt(A_*A_+c2)); mn("(1) PHI1 - D_AB",phi1-DAB)
    mn("(2) (4/3)(sum k(1-k) - 1/4) - eps",(4/3)*(k8*(1-k8)+k9*(1-k9)-.25)-eps)
    EE=LL@np.outer(ee,ee.conj())@H(LL); EP=LL@np.outer(ep,ep.conj())@H(LL); LamV=P(LL)@P(B1f)+P(B1f)@P(LL)
    for mu in mus:
        fx=lambda x: pos(s*EE+x*EP+WB-mu*LamV)-mu/4-(s+x)/4-trB/4
        f1,f0,fm=fx(1.),fx(0.),fx(-1.); dl=max(f1-f0,fm-f0,0)
        lhs=DAC+DBC; b1=fx(wo)-.75*mu*eps+r3*np.sqrt(eps*max(1-wo*wo,0)); b2=f0+np.sqrt(dl*dl+c2)-.75*mu*eps
        mn("(3a) Lemma TF bound (m=1) - (D_AC+D_BC)",b1-lhs); mn("(3b) chord bound - Lemma TF bound",b2-b1)
        if tyB=='m': continue
        # canonical parameters: e = alpha u9 + beta u8 (alpha>=0 real); W_B +1-vector w = gam v9 + dlt v8 (tyB r)
        ev_full=LL@ee; al=np.vdot(u[1],ev_full); be=np.vdot(u[0],ev_full); ph0=np.exp(-1j*np.angle(al)) if abs(al)>1e-12 else 1; al,be=al*ph0,be*ph0
        if tyB=='r':
            wv_,WV_=np.linalg.eigh(WBs); wfull=B1f@WV_[:,1]; ga=np.vdot(v[1],wfull); dt=np.vdot(v[0],wfull); g0=np.exp(-1j*np.angle(ga)) if abs(ga)>1e-12 else 1; ga,dt=ga*g0,dt*g0
            th=np.angle(dt) if abs(dt)>1e-12 else 0.; dt=dt*np.exp(-1j*th); be=be*np.exp(-1j*th)   # block-8 phase
            tB=2*np.arctan2(abs(dt),abs(ga))
            if dt.real<0: tB=2*np.pi-tB
        else: tB=0; be=abs(be)
        phi=np.angle(be)%(2*np.pi) if abs(be)>1e-12 else 0.
        if phi>np.pi: phi=2*np.pi-phi              # complex conjugation
        t=2*np.arctan2(abs(be),abs(al)); x=(np.arccos(min(k8,1))/2,np.arccos(min(k9,1))/2,t,tB,phi)
        for xv in (1.,0.,-1.): frerr=max(frerr,abs(canonF(x,s,xv,tyB,mu)-fx(xv)))
print("%d synthetic m = 1 models, (s, W_B type) counts %s"%(NM,cnt))
for k_,v_ in slack.items(): print("  min slack %-55s = %.3e"%(k_,v_))
print("  (4) max |f canonical frame - f model| over models, mu in %s, x in {1,0,-1}: %.2e"%(mus,frerr))
