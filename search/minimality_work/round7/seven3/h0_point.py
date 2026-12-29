"""seven3: re-find and print one tail with H_AB = 0 (nine cosines 1/2 for (A,B)) and min(D_AC, D_BC) > 0.55;
checks the triple constraint and all three tail numbers independently (NUMERICAL guidance; local optimisation)."""
import os; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(11)
def orth(M):
    u,s,vh=np.linalg.svd(M,full_matrices=False); return u
def cos2(Q1,Q2): return np.sort(np.linalg.svd(Q1.conj().T@Q2,compute_uv=False)**2)[::-1]
def Dnum(Q1,Q2): s=cos2(Q1,Q2)[:2]; return np.abs(s-.25).sum()
n,k=6,2
a=np.eye(n,dtype=complex)[:,:2]; e=np.eye(n,dtype=complex)[:,2:4]; b=.5*a+np.sqrt(3)/2*e
C=lambda p: orth((p[:n*k]+1j*p[n*k:]).reshape(n,k))
tri=lambda Cq: np.trace(a@a.conj().T@b@b.conj().T@Cq@Cq.conj().T)+1/8
best=None
for t in range(40):
    r=minimize(lambda p:-min(Dnum(a,C(p)),Dnum(b,C(p))),rng.normal(size=2*n*k),
               constraints=[{'type':'eq','fun':lambda p: np.array([tri(C(p)).real,tri(C(p)).imag])}],method='SLSQP',options={'maxiter':500,'ftol':1e-12})
    Cq=C(r.x)
    if abs(tri(Cq))<1e-9 and (best is None or -r.fun>best[0]): best=(-r.fun,Cq)
Cq=best[1]
print("triple constraint error |tr(PA PB PC) + 1/8| = %.1e"%abs(tri(Cq)))
print("squared tail cosines (A,B):",np.round(cos2(a,b),6)," D_AB = %.2e"%Dnum(a,b))
print("squared tail cosines (A,C):",np.round(cos2(a,Cq),6)," D_AC = %.4f"%Dnum(a,Cq))
print("squared tail cosines (B,C):",np.round(cos2(b,Cq),6)," D_BC = %.4f"%Dnum(b,Cq))
