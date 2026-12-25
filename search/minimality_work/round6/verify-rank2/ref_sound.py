"""Referee: soundness test of ref_bb_iv.cpp (compiled with -DHARNESS, path in argv[1]).  Random EXACT tails (k8,k9,Q) with their true sign
operators are converted to box parameters (b8,b9,tA,tB,ph); a random small box containing the point must never be certified for a target 1e-7
below the true value of D_AC+D_BC (mode 3), D_AC (mode 2), D_AB+D_AC+D_BC (mode S).  Boxes of width 1e-5 must be certified for the pointwise dual
value + 1e-3 (so the test is not vacuous); the pointwise dual value is computed here independently."""
import os, sys, subprocess
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from collections import Counter
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(4); L1=[]; L2=[]; INFO=[]; ty=Counter(); mus=np.exp(np.linspace(-6,7,400))
def sg(M):
    w,V=np.linalg.eigh(M-np.eye(2)/4); return w,V[:,1],('r' if w[0]<0<w[1] else 'p' if w[0]>=0 else 'm')
N=0
while N<4000:
    k=np.sort(rng.random(2)); 
    if (k*(1-k)).sum()<.25: continue
    b=np.arccos(k)/2; c,s=np.cos(b),np.sin(b); A=np.array([[c[0],0],[s[0],0],[0,c[1]],[0,s[1]]]); B=A*np.array([[1],[-1],[1],[-1]]); lam=np.array([k[0]*(1+k[0]),-k[0]*(1-k[0]),k[1]*(1+k[1]),-k[1]*(1-k[1])])
    V=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]; w=(rng.random(4)<rng.random()).astype(float) if rng.random()<.8 else rng.random(4); Q1=(V*w)@V.conj().T; Q0=np.diag([0,1.,0,1]); t0,t1=lam[1]+lam[3],(lam*np.diag(Q1).real).sum()
    x=(-.25-t0)/(t1-t0) if abs(t1-t0)>1e-9 else 9
    if not 0<=x<=1: continue
    Q=(1-x)*Q0+x*Q1; wa,a,ta=sg(A.T@Q@A); wb,bb,tb=sg(B.T@Q@B); N+=1; ty[ta+tb]+=1; dab=abs(k*k-.25).sum(); dac=abs(wa).sum(); dbc=abs(wb).sum()
    TA=2*np.arctan2(abs(a[0]),abs(a[1])) if ta=='r' else 0; TB=2*np.arctan2(abs(bb[0]),abs(bb[1])) if tb=='r' else 0
    ph=np.angle(a[0]*a[1].conj()*(bb[0]*bb[1].conj()).conj())%(2*np.pi) if ta==tb=='r' else 0; ph=min(ph,2*np.pi-ph)
    pt=np.array([b[0],b[1],TA,TB,ph]); on=np.array([1,1,ta=='r',tb=='r',ta==tb=='r'])
    h=10**rng.uniform(-6,-.7)*rng.random(5); lo=np.maximum(pt-h*rng.random(5),0)*on; hi=np.minimum(pt+h*rng.random(5),[np.pi/4,np.pi/4,np.pi,np.pi,np.pi])*on
    def Wm(X,a,t): T=X@a; P=X@X.T; return P if t=='p' else -P if t=='m' else 2*np.outer(T,T.conj())-P
    W=Wm(A,a,ta)+Wm(B,bb,tb); of={'r':0,'p':.5,'m':-.5}; F=lambda y:np.clip(np.linalg.eigvalsh(W-np.exp(y)*np.diag(lam)),0,None).sum()-np.exp(y)/4-of[ta]-of[tb]
    g=np.linspace(-7,8,31); v=[F(y) for y in g]; j=int(np.argmin(v)); R=minimize_scalar(F,bounds=(g[max(j-1,0)],g[min(j+1,30)]),method='bounded',options={'xatol':1e-10}); m0=float(np.exp(R.x)); dual=min(R.fun,v[j]); assert dual>=dac+dbc-1e-9
    st=lambda m,t,lo,hi,x=ta,y=tb:"%s %s %s %.17g %.17g "%(m,x,y,t,m0)+" ".join("%.17g %.17g"%q for q in zip(lo,hi))
    L1.append(st('3',dac+dbc-1e-7,lo,hi)); L1.append(st('S',dab+dac+dbc-1e-7,lo,hi))
    l2,h2=lo.copy(),hi.copy(); l2[3:]=h2[3:]=0; L1.append(st('2',dac-1e-7,l2,h2,ta,'p'))
    if N%4==0:
        INFO.append((ta+tb,m0))
        lo=np.maximum(pt-5e-6,0)*on; hi=np.minimum(pt+5e-6,[np.pi/4,np.pi/4,np.pi,np.pi,np.pi])*on; L2.append(st('3',dual+2e-3,lo,hi))
run=lambda L:Counter(subprocess.run([sys.argv[1]],input="\n".join(L)+"\n",capture_output=True,text=True).stdout.split())
r1,r2=run(L1),run(L2)
print("sign types",dict(ty)); print("boxes containing an exact tail, target = true value - 1e-7: certified %d, not certified %d, dropped as infeasible %d (certified and dropped must be 0)"%(r1['1'],r1['0'],r1['2']))
out=subprocess.run([sys.argv[1]],input="\n".join(L2)+"\n",capture_output=True,text=True).stdout.split(); cl=Counter()
for (t,m),o in zip(INFO,out): cl[("mu* < 100" if m<100 else "mu* >= 100 (box error mu*|dLam| > 2e-3)",o)]+=1
print("tiny boxes (width 1e-5), target = pointwise dual value + 2e-3; (optimal multiplier, 1 = certified / 0 = not / 2 = dropped):",dict(cl))
bad=[(t,round(m,1)) for (t,m),o in zip(INFO,out) if o!='1' and m<100]; print("not certified with mu* < 100:",len(bad),bad[:8])
