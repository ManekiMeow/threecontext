"""Referee: hunt for counterexamples to RK2-TAIL3 / TAIL2 / TAILSUM and check of RK2-NUM, over ALL tails.
Every tail is (k8,k9,Q): k_j the principal cosines of (A_R,B_R), Q the compression of P_C to span(A_R,B_R) (4-dim, ONB p8,m8,p9,m9);
every 0 <= Q <= 1 with tr(Lam Q) = -1/4 occurs (dilate Q to a projector, dim C_R = rank Q <= 4).  Q = V diag(sin^2 th) V*, V unitary, complex.
Local optimisation (SLSQP) with many random starts; also random feasible tails against (*)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1); T0=float(sys.argv[2]) if len(sys.argv)>2 else 15
def parts(x):
    b=np.pi/4*np.sin(x[:2])**2; c,s=np.cos(b),np.sin(b); k=np.cos(2*b)
    A=np.array([[c[0],0],[s[0],0],[0,c[1]],[0,s[1]]]); B=A*np.array([[1],[-1],[1],[-1]]); lam=np.array([k[0]*(1+k[0]),-k[0]*(1-k[0]),k[1]*(1+k[1]),-k[1]*(1-k[1])])
    V=np.linalg.qr(x[6:22].reshape(4,4)+1j*x[22:38].reshape(4,4))[0]; Q=(V*np.sin(x[2:6])**2)@V.conj().T
    return k,A,B,lam,Q
def ev(M): t=(M[0,0]+M[1,1]).real/2; r=np.hypot((M[0,0]-M[1,1]).real/2,abs(M[0,1])); return np.array([t+r,t-r])
def Ds(x):
    k,A,B,lam,Q=parts(x); return np.array([np.abs(k*k-.25).sum(),np.abs(ev(A.T@Q@A)-.25).sum(),np.abs(ev(B.T@Q@B)-.25).sum()])
def con(x): k,A,B,lam,Q=parts(x); return (lam*np.diag(Q).real).sum()+.25
def opt(goal,tau=0,tmax=T0):
    best=(-9,None); t0=time.time(); n=0
    while time.time()-t0<tmax:
        x0=rng.normal(size=38)*np.r_[np.ones(6)*2,np.ones(32)]; n+=1; cons=[{'type':'eq','fun':con}]
        if goal in('min3','min2'):
            ix=[0,1,2] if goal=='min3' else [0,1]; cons=[{'type':'eq','fun':lambda z:con(z[:-1])},{'type':'ineq','fun':lambda z:Ds(z[:-1])[ix]-z[-1]}]
            r=minimize(lambda z:-z[-1],np.append(x0,.3),jac=lambda z:-np.eye(39)[-1],constraints=cons,method='SLSQP',options={'maxiter':120}); x=r.x[:-1]; v=Ds(x)[ix].min()
        else:
            f={'sum':lambda x:-Ds(x).sum(),'dac':lambda x:-Ds(x)[1],'dac+dbc':lambda x:-Ds(x)[1:].sum()}[goal]
            if tau: cons.append({'type':'ineq','fun':lambda x:Ds(x)[0]-tau})
            r=minimize(f,x0,constraints=cons,method='SLSQP',options={'maxiter':120}); x=r.x; v=-f(x) if Ds(x)[0]>=tau-1e-7 else -9
        if abs(con(x))<1e-7 and v>best[0]: best=(v,np.round(Ds(x),4))
    return best,n
for g,tau,cl in (('min3',0,'< 7/12 (0.54)'),('min2',0,'RK2-NUM 0.6666'),('sum',0,'<= 1.86; RK2-NUM 7/4'),('dac',.75,'<= 0.58'),('dac',2/3,'<= 0.70'),('dac',7/12,'<= 0.745'),('dac+dbc',7/12,'agent: 1.065-1.067')):
    (v,d),n=opt(g,tau); print("max %-8s (D_AB >= %.4f): %.5f at (D_AB,D_AC,D_BC) = %s, %d starts; claim %s"%(g,tau,v,d,n,cl),flush=True)
