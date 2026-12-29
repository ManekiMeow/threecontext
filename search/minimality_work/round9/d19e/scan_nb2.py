# Guidance scan (numerical): refined DEG1-NB + (gamma_b, d_b) bounds of Thm 3.94 step 3 applied to b
# (G_b = f_A(b)+f_C(b) <= 1, gamma_b = G_b - 2/3, d_b = f_A(b)-f_C(b):
#  gamma^2 <= (u_b/(9c_b)) G(1-G),  d^2 (1 + u_b/(9c_b)) <= (u_b/(9c_b)) G ), f_A(b) = c_a + m.
import numpy as np
def feasible(n, NB=300, NA=300, NM=30, NF=60):
    k=n-1
    cb=np.linspace(1/326,1/9,NB)[:,None,None,None]
    ca=np.exp(np.linspace(np.log(1/326),np.log(1/25),NA))[None,:,None,None]
    t=np.linspace(0,1,NM)[None,None,:,None]
    f=np.linspace(0,1,NF)[None,None,None,:]
    mlo = k/9-ca; mhi = np.minimum(k/9,1-ca)
    m = mlo + t*(mhi-mlo)
    rho=ca/cb
    ok = (ca<cb) & (ca/(1-ca) <= cb*(1-9*cb)/(1-3*cb)**2) & (ca*(1+3*cb) <= cb*(1-cb)) & (mhi>=mlo)
    K=(3*cb-ca)/(1-ca); lam=cb-ca-m*K
    pm = np.maximum(m - m**2/(1-ca),0)
    b1=np.sqrt(2*ca*(1-cb)/(1-ca)); arg=1-9*cb-rho*(1-3*cb)**2/(1-ca)
    b2=0.5*np.sqrt(np.maximum(arg,0))
    ok = ok & (arg>=0) & (np.abs(lam) <= 2*np.sqrt(cb)*np.sqrt(pm)*np.minimum(b1,b2))
    fA = ca+m; fC = f*(1-fA); G=fA+fC; d=fA-fC; ub=1-9*cb; r=ub/(9*cb)
    ok = ok & ((G-2/3)**2 <= r*G*(1-G)+1e-15) & (d**2*(1+r) <= r*G+1e-15)
    ok = ok.any(axis=3)
    if not ok.any(): return None
    idx=np.argwhere(ok)
    CB=cb[idx[:,0],0,0,0]; CA=ca[0,idx[:,1],0,0]; q=CA/CB
    return dict(qmin=q.min(), qmax=q.max(), camin=CA.min(), camax=CA.max(), cbmin=CB.min(), cbmax=CB.max())
for n in range(2,8):
    r=feasible(n)
    print(n, None if r is None else {k:round(float(v),5) for k,v in r.items()})
