"""Referee hunt for R56-TAIL3LE counterexamples: A*, B* 2-planes in C^4, Q = V diag(q) V^* with 0 <= q <= 1 (any contraction
on span(A*+B*) suffices since every term only sees P Q P, P the projector onto A*+B*), constraint 2 Re tr(P_A P_B Q) <= -1/4.
Maximise t s.t. D_AB, D_AC, D_BC >= t (SLSQP, random starts)."""
import numpy as np, sys
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); n=4
tn=lambda M: np.abs(np.linalg.eigvalsh((M+M.conj().T)/2)).sum()
def unpack(x):
    a=(x[0:8]+1j*x[8:16]).reshape(4,2); b=(x[16:24]+1j*x[24:32]).reshape(4,2); V=(x[32:48]+1j*x[48:64]).reshape(4,4)
    qa=np.linalg.qr(a)[0]; qb=np.linalg.qr(b)[0]; W=np.linalg.qr(V)[0]; q=np.clip(x[64:68],0,1)
    return qa,qb,W@np.diag(q)@W.conj().T
def nums(x):
    qa,qb,Q=unpack(x); PA=qa@qa.conj().T; PB=qb@qb.conj().T
    DAB=tn(qa.conj().T@PB@qa-np.eye(2)/4); DAC=tn(qa.conj().T@Q@qa-np.eye(2)/4); DBC=tn(qb.conj().T@Q@qb-np.eye(2)/4)
    return DAB,DAC,DBC,2*np.trace(PA@PB@Q).real
best=0; bx=None
for s in range(int(sys.argv[2])):
    x0=np.r_[rng.normal(size=64),rng.uniform(0,1,4),0.3]
    cons=[{'type':'ineq','fun':lambda x,i=i: nums(x[:68])[i]-x[68]} for i in range(3)]+[{'type':'ineq','fun':lambda x: -0.25-nums(x[:68])[3]}]
    bnds=[(None,None)]*64+[(0,1)]*4+[(0,1)]
    try:
        r=minimize(lambda x:-x[68],x0,method='SLSQP',constraints=cons,bounds=bnds,options={'maxiter':400,'ftol':1e-10})
    except Exception as e: continue
    d=nums(r.x[:68]); v=min(d[:3]) if d[3]<=-0.25+1e-7 else 0
    if v>best: best=v; bx=d
print("seed",sys.argv[1],"best min(D_AB,D_AC,D_BC) =",best,"at",bx)
