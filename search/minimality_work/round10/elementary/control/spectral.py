"""Numerical attempt to violate the two spectral inputs of the model, Q <= 81/4 and F <= 41/20 off psi, for three contexts of ten events.
Relaxed problem: three 9-dimensional subspaces (the contexts without psi) of C^(18+e) or R^(18+e) with projections P, Q, R and tr PQR = -1. The last
condition is sum_x <g_x|P_Y P_Z|g_x> = 0, which holds without triangles. Then Q = 6 + 2(tr PQ + tr PR + tr QR) and F = P + Q + R off psi.
Maximization with an augmented Lagrangian and L-BFGS; starting points are nine planar three-line stars with perturbations of eight sizes (random
starting points end in stationary points that violate the constraint).      usage: spectral.py Q|F e r|c starts seed"""
import sys,time,numpy as np; from scipy.optimize import minimize
what,e,field,starts,seed=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); m=18+e; k=9; cx=field=='c'; rng=np.random.default_rng(seed); t=time.time()
def unpack(z):
    z=z.reshape(3,-1); return [(a[:m*k]+1j*a[m*k:]).reshape(m,k) if cx else a.reshape(m,k) for a in z]
def proj(X): W=X@np.linalg.inv(X.conj().T@X); return W@X.conj().T,W
def pairs(P): return np.real(np.trace(P[0]@P[1])+np.trace(P[0]@P[2])+np.trace(P[1]@P[2]))
def fun(z,lam,mu):
    P,W=zip(*[proj(X) for X in unpack(z)]); a,b,c=P; q=np.trace(a@b@c)+1
    if what=='Q': f=pairs(P); D=[b+c,a+c,a+b]
    else: w,v=np.linalg.eigh(a+b+c); f=w[-1]; D=[np.outer(v[:,-1],v[:,-1].conj())]*3
    cr,ci=lam[0]+mu*q.real,lam[1]+mu*q.imag; g=[]
    for x,T in enumerate((b@c,c@a,a@b)):
        M=-D[x]+cr*(T+T.conj().T)/2+ci*(T-T.conj().T)/2j; G=2*(M-P[x]@M)@W[x]; g.append(np.concatenate([G.real.ravel(),G.imag.ravel()]) if cx else G.real.ravel())
    return -f+lam[0]*q.real+lam[1]*q.imag+mu/2*abs(q)**2,np.concatenate(g)
values=[]
for s in range(starts):
    size=[.05,.15,.3,.5,.8,1.2,2.,4.][s%8]; Z=[]
    for x in range(3):
        X=np.zeros((m,k)); X[:9]=np.cos(2*np.pi*x/3)*np.eye(9); X[9:18]=np.sin(2*np.pi*x/3)*np.eye(9); X+=size*rng.normal(size=(m,k)); Z.append(np.concatenate([X.ravel(),size*rng.normal(size=m*k)]) if cx else X.ravel())
    z=np.concatenate(Z); lam=np.array([rng.choice([1.5,2.,3.,5.]),0.]); mu=200.
    for it in range(20):
        z=minimize(fun,z,args=(lam,mu),jac=True,method='L-BFGS-B',options=dict(maxiter=600,maxcor=20,ftol=1e-15,gtol=1e-9)).x; P=[proj(X)[0] for X in unpack(z)]; q=np.trace(P[0]@P[1]@P[2])+1; lam=lam+mu*np.array([q.real,q.imag]); mu=min(mu*1.5,3000.)
        if abs(q)<1e-9 and it>5: break
    if abs(q)<1e-6: values.append(6+2*pairs(P) if what=='Q' else np.linalg.eigvalsh(sum(P))[-1])
print(what,'dimension',m+1,'real' if field=='r' else 'complex','feasible',len(values),'of',starts,'largest value %.6f'%max(values),'bound',81/4 if what=='Q' else 41/20,'%.0fs'%(time.time()-t))
