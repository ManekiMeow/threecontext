"""seven3 (NUMERICAL guidance only): for seven-plane tails (A_R, B_R 2-dim, C_R k-dim, tr(P_A P_B P_C) = -1/8 on R),
the budget number P_AB = 4 tr(P_A E P_B E) - 2 Re tr(P_A P_B E), E = P_A + P_B + P_C - 3/2 on R (S2-BUDGET; E = 0 on psi
and on the trine planes, so P is a tail quantity), against the tail number D_AB.  Range of P_AB when D_AB is small."""
import os; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(2)
def orth(M):
    u,s,vh=np.linalg.svd(M,full_matrices=False); return u
def Dnum(Q1,Q2):
    s=np.linalg.svd(Q1.conj().T@Q2,compute_uv=False)[:2]; return np.abs(s**2-.25).sum()
def tails(p,n,k):
    q=lambda o,m: (p[o:o+n*m]+1j*p[o+n*m:o+2*n*m]).reshape(n,m)
    A=orth(q(0,2)); B=orth(q(4*n,2)); C=orth(q(8*n,k)); return A,B,C
def Pnum(A,B,C):
    n=A.shape[0]; PA,PB,PC=A@A.conj().T,B@B.conj().T,C@C.conj().T; E=PA+PB+PC-1.5*np.eye(n)
    return (4*np.trace(PA@E@PB@E)-2*np.trace(PA@PB@E)).real
def triple(A,B,C):
    PA,PB,PC=A@A.conj().T,B@B.conj().T,C@C.conj().T; v=np.trace(PA@PB@PC)+1/8; return np.array([v.real,v.imag])
for (n,k) in [(6,2),(6,3)]:
    m=8*n+2*n*k
    for dmax in [0.02,0.54]:
        best=[-9,9]
        for sgn in [1,-1]:
            for t in range(6):
                p0=rng.normal(size=m)
                cons=[{'type':'eq','fun':lambda p: triple(*tails(p,n,k))},
                      {'type':'ineq','fun':lambda p: dmax-Dnum(*tails(p,n,k)[:2])}]
                r=minimize(lambda p: -sgn*Pnum(*tails(p,n,k)),p0,constraints=cons,method='SLSQP',options={'maxiter':300})
                A,B,C=tails(r.x,n,k)
                if np.abs(triple(A,B,C)).max()<1e-7 and Dnum(A,B)<=dmax+1e-7:
                    v=Pnum(A,B,C)
                    if sgn==1: best[0]=max(best[0],v)
                    else: best[1]=min(best[1],v)
        print("n=%d k=%d  D_AB<=%.2f:  P_AB in [%.4f, %.4f]"%(n,k,dmax,best[1],best[0]),flush=True)
