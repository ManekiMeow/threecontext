"""Dual (Lagrangian) upper bound for D_AC + D_BC at fixed principal cosines (k8,k9) of the 2-dim tails A_R, B_R.
Q = compression of P_C to A_R + B_R, 0 <= Q <= 1, tr(Lam Q) = 2 Re tr(P_A P_B P_C) = -1/4, Lam = P_A P_B + P_B P_A.
D_AC = tr(W_A (Q_A - 1/4)) for the sign operator W_A (reflection, or +1).  For every mu >= 0
  D_AC + D_BC <= tr( W_A + W_B - mu Lam )_+ - mu/4 - (tr W_A + tr W_B)/4.
Basis: (p8,m8,p9,m9), u = cp p + cm m, v = cp p - cm m, cp = sqrt((1+k)/2), cm = sqrt((1-k)/2)."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
def ub(k8,k9,tA,tB,ph,mu,refA=True,refB=True):
    """vectorised over equal-shape arrays"""
    k8,k9,tA,tB,ph,mu=np.broadcast_arrays(k8,k9,tA,tB,ph,mu); N=k8.shape
    def vec(k8,k9,t,phase,sg):
        # top vector cos(t/2) x9 + e^{i phase} sin(t/2) x8 ; x = u (sg=+1) or v (sg=-1)
        c8p,c8m=np.sqrt((1+k8)/2),np.sqrt((1-k8)/2); c9p,c9m=np.sqrt((1+k9)/2),np.sqrt((1-k9)/2)
        a=np.exp(1j*phase)*np.sin(t/2); b=np.cos(t/2)
        plus=np.stack([a*c8p,sg*a*c8m,b*c9p,sg*b*c9m],-1)
        a2=np.exp(1j*phase)*np.cos(t/2); b2=-np.sin(t/2)
        minus=np.stack([a2*c8p,sg*a2*c8m,b2*c9p,sg*b2*c9m],-1)
        return plus,minus
    M=np.zeros(N+(4,4),dtype=complex); off=0.0
    for t,phase,sg,ref in ((tA,ph,1,refA),(tB,np.zeros(N),-1,refB)):
        p,m=vec(k8,k9,t,phase,sg)
        M=M+p[...,:,None]*p[...,None,:].conj()+(-1 if ref else 1)*m[...,:,None]*m[...,None,:].conj()
        if not ref: off+=0.5
    lam=np.stack([k8*(1+k8),-k8*(1-k8),k9*(1+k9),-k9*(1-k9)],-1)
    idx=np.arange(4); M[...,idx,idx]-=mu[...,None]*lam
    ev=np.linalg.eigvalsh(M)
    return np.clip(ev,0,None).sum(-1)-mu/4-off
def g(k8,k9,tA,tB,ph,refA=True,refB=True,mus=np.linspace(0,3,31)):
    vals=np.stack([ub(k8,k9,tA,tB,ph,m*np.ones_like(np.asarray(k8,dtype=float)),refA,refB) for m in mus],0)
    i=vals.argmin(0); return vals.min(0),mus[i]
if __name__=="__main__":
    from scipy.optimize import minimize
    rng=np.random.default_rng(0)
    def sample(N):
        out=[]
        while sum(len(o) for o in out)<N:
            k8=rng.uniform(0,1,N); k9=rng.uniform(.7,1,N); D=np.abs(k8**2-.25)+np.abs(k9**2-.25)
            ok=(k8<=k9)&(D>=7/12)&((k8-.5)**2+(k9-.5)**2<=.25); out.append(np.column_stack([k8,k9])[ok])
        return np.concatenate(out)[:N]
    for refA,refB in ((True,True),(False,True),(False,False)):
        N=6000; k=sample(N); tA,tB,ph=rng.uniform(0,np.pi,N),rng.uniform(0,np.pi,N),rng.uniform(0,np.pi,N)
        v,m=g(k[:,0],k[:,1],tA,tB,ph,refA,refB); top=np.argsort(-v)[:12]; best=(-1,None)
        for i in top:
            def f(x):
                k8,k9=x[0],x[1]; D=abs(k8*k8-.25)+abs(k9*k9-.25)
                pen=50*max(0,7/12-D)+50*max(0,(k8-.5)**2+(k9-.5)**2-.25)+50*max(0,-k8)
                if not(0<=k8<=1 and 0<=k9<=1): return 10
                return -g(np.array([k8]),np.array([k9]),np.array([x[2]]),np.array([x[3]]),np.array([x[4]]),refA,refB,np.linspace(0,3,61))[0][0]+pen
            r=minimize(f,[k[i,0],k[i,1],tA[i],tB[i],ph[i]],method='Nelder-Mead',options={'maxiter':250,'xatol':1e-4,'fatol':1e-6})
            if -r.fun>best[0]: best=(-r.fun,np.round(r.x,3))
        print("types refl A/B",refA,refB," random max %.4f, refined max D_AC+D_BC bound = %.4f at %s ; target 7/6 = %.4f"%(v.max(),best[0],best[1],7/6))
