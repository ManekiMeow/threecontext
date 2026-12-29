# Guidance scan (numerical, not a proof): refined DEG1-NB inequality.
# d=19, N_B(a)={b}, n=|N_A(b)|, k=n-1, M=N_A(b)-a, m=m(M) in [k/9-c_a, min(k/9,1-c_a)].
# Column identity (3.116(e)): lam = c_b - c_a - m*K, K=(3c_b-c_a)/(1-c_a), and
# |lam| <= 2 s_b sqrt(m - m^2/(1-c_a)) * min( sqrt(2c_a(1-c_b)/(1-c_a)), 0.5*sqrt(1-9c_b - rho(1-3c_b)^2/(1-c_a)) )
# constraints: 1/326 < c_a <= 1/25, c_a < c_b <= 1/9, c_a/(1-c_a) <= c_b(1-9c_b)/(1-3c_b)^2, c_a(1+3c_b) <= c_b(1-c_b)
import numpy as np
def feasible(n, NB=600, NA=600, NM=60, use_ub=True, mlow_refined=True):
    k=n-1
    cb=np.linspace(1/326,1/9,NB)[:,None,None]
    ca=np.exp(np.linspace(np.log(1/326),np.log(1/25),NA))[None,:,None]
    t=np.linspace(0,1,NM)[None,None,:]
    mlo = (k/9-ca) if mlow_refined else k*(1/9-ca)
    mhi = np.minimum(k/9,1-ca)
    m = mlo + t*(mhi-mlo)
    rho=ca/cb
    ok = np.broadcast_to((ca<cb) & (ca/(1-ca) <= cb*(1-9*cb)/(1-3*cb)**2) & (ca*(1+3*cb) <= cb*(1-cb)), (NB,NA,NM)).copy()
    K=(3*cb-ca)/(1-ca)
    lam=cb-ca-m*K
    pm = np.maximum(m - m**2/(1-ca),0)
    b1=np.sqrt(2*ca*(1-cb)/(1-ca))
    arg=1-9*cb-rho*(1-3*cb)**2/(1-ca)
    ok &= arg>=0
    b2=0.5*np.sqrt(np.maximum(arg,0))
    bnd = np.minimum(b1,b2) if use_ub else b1
    ok &= np.abs(lam) <= 2*np.sqrt(cb)*np.sqrt(pm)*bnd
    ok = ok & (mhi>=mlo)
    if not ok.any(): return None
    idx=np.argwhere(ok)
    CB=cb[idx[:,0],0,0]; CA=ca[0,idx[:,1],0]
    q=CA/CB
    return dict(qmin=q.min(), qmax=q.max(), camin=CA.min(), camax=CA.max(), cbmin=CB.min(), cbmax=CB.max(), npts=len(idx))
for n in range(2,11):
    r_old=feasible(n,use_ub=False,mlow_refined=False)
    r_new=feasible(n)
    print(n,'old:',None if r_old is None else {k:round(v,5) for k,v in r_old.items()})
    print(n,'new:',None if r_new is None else {k:round(v,5) for k,v in r_new.items()})
