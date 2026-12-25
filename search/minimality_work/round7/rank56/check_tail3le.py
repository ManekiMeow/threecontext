"""Sanity check (numerical, no proof) of the scope of R56-TAIL3LE: 2-dim A, B, a general contraction 0 <= Q <= 1 (not a projector)
and the inequality Re tr(P_A P_B Q) <= -1/8.  Local maximisation of min(D_AB, D_AC, D_BC); must stay below 0.54 (proved bound)."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3); n=6
def unp(v):
    A=np.linalg.qr(v[:2*n].reshape(n,2))[0]; B=np.linalg.qr(v[2*n:4*n].reshape(n,2))[0]
    V=np.linalg.qr(v[4*n:4*n+n*n].reshape(n,n))[0]; q=1/(1+np.exp(-v[4*n+n*n:4*n+n*n+n])); return A,B,(V*q)@V.T
def Ds(v):
    A,B,Q=unp(v); f=lambda M:np.abs(np.linalg.eigvalsh(M)-.25).sum()
    return np.array([f(A.T@B@B.T@A),f(A.T@Q@A),f(B.T@Q@B)])
def cons(v): A,B,Q=unp(v); return -1/8-np.trace(A@A.T@B@B.T@Q)
best=0; nv=4*n+n*n+n
for t in range(18):
    x0=np.r_[rng.normal(size=nv),.3]
    r=minimize(lambda x:-x[-1],x0,method='SLSQP',constraints=[{'type':'ineq','fun':lambda x:cons(x[:-1])}]+
               [{'type':'ineq','fun':(lambda x,w=w:Ds(x[:-1])[w]-x[-1])} for w in range(3)],options={'maxiter':250,'ftol':1e-11})
    if cons(r.x[:-1])>-1e-8: best=max(best,Ds(r.x[:-1]).min())
print("contractions, Re tr(PA PB Q) <= -1/8: best local max-min = %.4f (proved: < 0.54)"%best)
