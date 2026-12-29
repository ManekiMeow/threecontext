"""Guidance only (local optimisation, real models): for n_t = 7 - e, maximise D_AB + D_AC subject to D_BC >= 7/12 (builder of opt_nt.py)."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
e,n1,k,seed,reps=[int(v) for v in sys.argv[1:6]]
sys.argv=[sys.argv[0],str(e),str(n1),str(k),str(seed),"0"]
NREP=reps
src=open("/home/user/threecontext/search/minimality_work/round6/rank2/opt_nt.py").read().split("nv=(e+n1)*2")[0]; exec(src)
nv=(e+n1)*2+n1*2+n1*k; best=None
for _ in range(NREP):
    r=minimize(lambda v:-(Ds(v)["AB"]+Ds(v)["AC"]),rng.normal(size=nv),constraints=[{'type':'eq','fun':tr},{'type':'ineq','fun':lambda v:Ds(v)["BC"]-7/12}],method='SLSQP',options={'maxiter':200,'ftol':1e-9})
    d=Ds(r.x)
    if abs(tr(r.x))<1e-7 and d["BC"]>7/12-1e-6 and (best is None or -r.fun>best[0]): best=(-r.fun,{a:round(float(b),4) for a,b in d.items()},np.round(np.linalg.norm(unp(r.x)[3][e:2*e],axis=1)**2,3))
print("n_t=%d n1=%d k=%d: max(D_AB+D_AC | D_BC>=7/12) found %s"%(7-e,n1,k,best))
