"""Referee hunt (guidance): full-context tail numbers D_AB = tr|Y_B^A|, D_AC = tr|Y_C^A|, D_BC = tr|Y_C^B| for r = 2, n_t = 7 - m,
complex models in R = N (+) R1 (R56-STR normal form), eps = tr Gamma*Gamma fixed, triangle-free trace tr(P_L Pi_B Pi_C) = -1/8.
Maximise min(D_AB, D_AC, D_BC) by SLSQP.  usage: m k n1 eps seed starts"""
import numpy as np, sys
from scipy.optimize import minimize
m,k,n1=[int(a) for a in sys.argv[1:4]]; eps0=float(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5])); S=int(sys.argv[6])
r3=np.sqrt(3)/2; d=2*m+n1; I=np.eye(d,dtype=complex); u=I[:,:m]; ph=I[:,m:2*m]; R1=I[:,2*m:]
b=u/2+r3*ph; c=u/2-r3*ph
tn=lambda M: np.abs(np.linalg.eigvalsh((M+M.conj().T)/2)).sum()
q=lambda M: np.linalg.qr(M)[0]; P=lambda Q: Q@Q.conj().T
sh=[(m+n1,2),(n1,2),(n1,k)]; sz=[2*a*bb for a,bb in sh]; nv=sum(sz)
def unp(v):
    out=[];i=0
    for (a,bb),s in zip(sh,sz): w=v[i:i+s]; out.append((w[:a*bb]+1j*w[a*bb:]).reshape(a,bb)); i+=s
    Lr,Y,Z=out; Lc=np.zeros((d,2),dtype=complex); Lc[m:,:]=Lr; L=q(Lc); return L,R1@q(Y),R1@q(Z)
def quant(v):
    L,B1,C1=unp(v); PB=P(b)+P(B1); PC=P(c)+P(C1); AR=np.hstack([u,L])
    YB=AR.conj().T@PB@AR-np.eye(m+2)/4; YC=AR.conj().T@PC@AR-np.eye(m+2)/4
    DBC=tn(B1.conj().T@P(C1)@B1-np.eye(2)/4); Gam=ph.conj().T@L
    return np.array([tn(YB),tn(YC),DBC]), np.trace(Gam.conj().T@Gam).real, np.trace(L.conj().T@PB@PC@L)
best=(0,None)
for s in range(S):
    x0=np.r_[rng.normal(size=nv),0.3]
    cons=[{'type':'eq','fun':lambda x: quant(x[:-1])[1]-eps0},
          {'type':'eq','fun':lambda x: quant(x[:-1])[2].real+1/8},{'type':'eq','fun':lambda x: quant(x[:-1])[2].imag}]
    cons+=[{'type':'ineq','fun':lambda x,i=i: quant(x[:-1])[0][i]-x[-1]} for i in range(3)]
    try: res=minimize(lambda x:-x[-1],x0,method='SLSQP',constraints=cons,options={'maxiter':300,'ftol':1e-10})
    except Exception: continue
    D,e,t=quant(res.x[:-1])
    if abs(e-eps0)<1e-6 and abs(t+1/8)<1e-7 and D.min()>best[0]: best=(D.min(),np.round(D,4))
print("m=%d k=%d eps=%g seed=%s: best min(D_AB,D_AC,D_BC) = %.4f %s"%(m,k,eps0,sys.argv[5],best[0],best[1]))
