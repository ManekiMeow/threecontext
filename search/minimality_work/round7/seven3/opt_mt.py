"""seven3 (NUMERICAL guidance only): m(t) = max over seven-plane tails with D_AB <= t of min(D_AC, D_BC)
(complex tails, dim R = 6, dim C_R = k; triple constraint tr(P_A P_B P_C) = -1/8).  If m(t) < 7/12, RK2-DEG+ forces a
cross-degree >= 4 in BOTH pairs (A,C) and (B,C) whenever D_AB <= t (only a guide: local optimisation, not a bound)."""
import os; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(5)
def orth(M):
    u,s,vh=np.linalg.svd(M,full_matrices=False); return u
def Dnum(Q1,Q2):
    s=np.linalg.svd(Q1.conj().T@Q2,compute_uv=False)[:2]; return np.abs(s**2-.25).sum()
def tails(p,n,k):
    q=lambda o,m: (p[o:o+n*m]+1j*p[o+n*m:o+2*n*m]).reshape(n,m)
    return orth(q(0,2)),orth(q(4*n,2)),orth(q(8*n,k))
def triple(A,B,C):
    v=np.trace(A@A.conj().T@B@B.conj().T@C@C.conj().T)+1/8; return np.array([v.real,v.imag])
n=6
for k in [2,3]:
    for t in [0.0,0.1,0.25,0.4,0.54]:
        best=-1; m=8*n+2*n*k
        for it in range(10):
            p0=rng.normal(size=m)
            cons=[{'type':'eq','fun':lambda p: triple(*tails(p,n,k))},
                  {'type':'ineq','fun':lambda p: t-Dnum(*tails(p,n,k)[:2])}]
            obj=lambda p: -min(Dnum(tails(p,n,k)[0],tails(p,n,k)[2]),Dnum(tails(p,n,k)[1],tails(p,n,k)[2]))
            r=minimize(obj,p0,constraints=cons,method='SLSQP',options={'maxiter':300})
            A,B,C=tails(r.x,n,k)
            if np.abs(triple(A,B,C)).max()<1e-7 and Dnum(A,B)<=t+1e-7: best=max(best,-r.fun)
        print("k=%d  D_AB<=%.2f : max min(D_AC,D_BC) = %.4f"%(k,t,best),flush=True)
