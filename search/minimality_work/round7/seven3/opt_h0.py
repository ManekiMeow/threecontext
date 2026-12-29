"""seven3 (NUMERICAL guidance only): tails with H_AB = 0 (A_R, B_R isoclinic at 60 degrees) and the triple constraint
tr(P_A P_B P_C) = -1/8; maximise min(D_AC, D_BC).  If the maximum is >= 0.54, a D-empty (A,B) pair is consistent with
every tail statement, so no argument using only D-edges and tail numbers can close the seven-plane case."""
import os; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def orth(M):
    u,s,vh=np.linalg.svd(M,full_matrices=False); return u
def Dnum(Q1,Q2):
    s=np.linalg.svd(Q1.conj().T@Q2,compute_uv=False)[:2]; return np.abs(s**2-.25).sum()
def run(n,k,real=True,starts=60):
    best=(-1,None)
    a=np.eye(n)[:,:2]; e=np.eye(n)[:,2:4]; b=.5*a+np.sqrt(3)/2*e
    m=n*k*(1 if real else 2)
    def C(p):
        X=p[:n*k].reshape(n,k)+(0 if real else 1j*p[n*k:].reshape(n,k)); return orth(X)
    def obj(p):
        Cq=C(p); return -min(Dnum(a,Cq),Dnum(b,Cq))
    def con(p):
        Cq=C(p); PC=Cq@Cq.conj().T; v=np.trace(a@a.T@b@b.T@PC)+1/8; return np.array([v.real,v.imag])
    for t in range(starts):
        p0=rng.normal(size=m)
        r=minimize(obj,p0,constraints=[{'type':'eq','fun':con}],method='SLSQP',options={'maxiter':400,'ftol':1e-10})
        if r.success and np.abs(con(r.x)).max()<1e-8 and -r.fun>best[0]: best=(-r.fun,r.x)
    return best[0]
for (n,k) in [(4,2),(5,2),(6,2),(5,3),(6,3),(7,3)]:
    print(n,k,"real  max min(D_AC,D_BC) with H_AB=0: %.4f"%run(n,k,True,40))
print("complex (6,2): %.4f"%run(6,2,False,30))
