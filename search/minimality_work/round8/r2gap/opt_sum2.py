"""CHECK of the asymmetric reading (guidance). Same as opt_sum.py but both compressions required NOT negative definite (types p/r).
GUIDANCE ONLY. Tail problem of R56-TAIL3LE (real, Q = P_C1 projector of rank k in R^n, which covers contractions by dilation):
maximise D_AC + D_BC subject to D_AB >= tau1 and Re tr(P_A P_B Q) <= -1/8.  usage: opt_sum.py n k tau1 seed reps"""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
n,k=int(sys.argv[1]),int(sys.argv[2]); t1=float(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4])); reps=int(sys.argv[5])
tn=lambda M:np.abs(np.linalg.eigvalsh(M)).sum()
def unp(v): return [np.linalg.qr(v[i*n*4:(i*n*4+n*d)].reshape(n,d))[0] for i,d in enumerate((2,2,k))]
def D(v):
    A,B,C=unp(v); PC=C@C.T
    return np.array([tn(A.T@B@B.T@A-np.eye(2)/4),tn(A.T@PC@A-np.eye(2)/4),tn(B.T@PC@B-np.eye(2)/4),np.trace(A@A.T@B@B.T@PC),np.linalg.eigvalsh(A.T@PC@A)[-1]-.25,np.linalg.eigvalsh(B.T@PC@B)[-1]-.25])
best=None
for _ in range(reps):
    x0=rng.normal(size=12*n)
    cons=[{'type':'ineq','fun':lambda v:D(v)[0]-t1},{'type':'ineq','fun':lambda v:-1/8-D(v)[3]},{'type':'ineq','fun':lambda v:D(v)[4]},{'type':'ineq','fun':lambda v:D(v)[5]}]
    r=minimize(lambda v:-(D(v)[1]+D(v)[2]),x0,constraints=cons,method='SLSQP',options={'maxiter':500,'ftol':1e-12})
    d=D(r.x)
    if d[0]>=t1-1e-7 and d[3]<=-1/8+1e-7 and d[4]>=-1e-7 and d[5]>=-1e-7:
        if best is None or d[1]+d[2]>best[0]: best=(d[1]+d[2],np.round(d,4))
print("types p/r: n=%d k=%d tau1=%.3f: max D_AC+D_BC = %.4f  (D_AB, D_AC, D_BC, tr) = %s"%(n,k,t1,best[0],best[1]),flush=True)
