import sys; sys.argv=['x','12','12','7']
exec(open('deltaq3.py').read().split("for pat in pats:")[0])
import numpy as np, math
from scipy.optimize import minimize
pat=[(2,8)]; nf=0
best=None
for s in range(12):
    z0=np.concatenate([[rng.normal(0,2)],rng.normal(0,0.6,len(pat)),rng.normal(0,1,nf)])
    r=minimize(obj,z0,args=(pat,nf),method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-9,'fatol':1e-11})
    Q,bv,av,T,nd=parts(r.x,pat,nf)
    print(f"Q={Q:.4f} bv={bv:.2e} av={av:.2e} T={T:.5f} nd={nd} z={r.x}")
