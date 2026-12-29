# For S18 with t in (1/2,1): uncovered Z-pairs form complete bipartite blocks K(p,p') between classes
# with tan(th)tan(th') = T = 1/(3(4t-1)) and opposite phases. For each minimal pattern with >= 13 pairs,
# maximise tau = sum tan^2 subject to sum sin^2 = 1 and balance sum sin(2th) e^{i phi} = 0.
# Compare with the (Y-ineq) requirement tau >= 1/(6 t (1-t)).
import os
os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
patterns={'K27':[(2,7)],'K35':[(3,5)],'K44':[(4,4)],'K26+K11':[(2,6),(1,1)],'K34+K11':[(3,4),(1,1)],'K33+K22':[(3,3),(2,2)]}
def setup(pat,T):
    nb=len(pat); nev=sum(p+q for p,q in pat); nf=10-nev
    # variables: log x_i (nb), phi_i (nb-1), u_e (nf) in (0,1) via v, phi_e (nf)
    def unpack(z):
        lx=z[:nb]; ph=np.concatenate([[0.0],z[nb:2*nb-1]]); k=2*nb-1
        v=z[k:k+nf]; phe=z[k+nf:k+2*nf]
        u=1/(1+np.exp(-v))*0.999999
        return np.exp(lx),ph,u,phe
    def parts(z):
        x,ph,u,phe=unpack(z)
        xp=T/x
        s2=lambda y: y*y/(1+y*y)
        budget=sum(p*s2(x[i])+q*s2(xp[i]) for i,(p,q) in enumerate(pat))+u.sum()
        bal=sum((p*2*x[i]/(1+x[i]**2)-q*2*xp[i]/(1+xp[i]**2))*np.exp(1j*ph[i]) for i,(p,q) in enumerate(pat))
        bal=bal+np.sum(2*np.sqrt(u*(1-u))*np.exp(1j*phe))
        tau=sum(p*x[i]**2+q*xp[i]**2 for i,(p,q) in enumerate(pat))+np.sum(u/(1-u))
        return budget,bal,tau
    dim=nb+(nb-1)+2*nf
    return dim,parts
def maxtau(pat,t,starts=40):
    T=1/(3*(4*t-1))
    dim,parts=setup(pat,T)
    best=-np.inf; bestz=None
    cons=[{'type':'eq','fun':lambda z: parts(z)[0]-1},
          {'type':'eq','fun':lambda z: np.real(parts(z)[1])},
          {'type':'eq','fun':lambda z: np.imag(parts(z)[1])}]
    for s in range(starts):
        z0=rng.normal(size=dim); z0[:len(pat)]=np.log(np.sqrt(T))+0.5*rng.normal(size=len(pat))
        try:
            r=minimize(lambda z:-parts(z)[2],z0,constraints=cons,method='SLSQP',options={'maxiter':500,'ftol':1e-12})
        except Exception as e:
            continue
        b,bal,tau=parts(r.x)
        if abs(b-1)<1e-7 and abs(bal)<1e-7 and tau>best:
            best=tau; bestz=r.x
    return best
for name,pat in patterns.items():
    row=[]
    for t in [0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.99]:
        mt=maxtau(pat,t,starts=25)
        need=1/(6*t*(1-t))
        row.append(f"t={t}: max tau={mt:.3f} need={need:.3f}{' OK' if mt<need else ' !!'}")
    print(name); print('\n'.join('   '+r for r in row))
