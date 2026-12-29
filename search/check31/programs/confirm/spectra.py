"""S1 second half: maximize the claimed quantities over all spectra allowed by the trace, the cost identity and the comparison inequalities (i)-(iv).
order of the 28 variables: u1>=..>=u4>=0 (values -u), v1>=..>=v4>=0, 11 further kept values w in [-u4,v4], 9 discarded m in [0,3-u1] (values -3+m)"""
import sys,numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3); n=28
def s_of(z): return np.r_[-z[:4],z[4:8],z[8:19],-3+z[19:]]
sg=np.r_[-np.ones(4),np.ones(24)]
e=np.zeros(28); e[19:]=1
def lin():
    C=[];d=[]           # C z + d >= 0
    def add(c,k=0.0): C.append(c); d.append(k)
    I=np.eye(28)
    for i in range(3): add(I[i]-I[i+1]); add(I[4+i]-I[5+i])
    add(I[3]); add(I[7])
    for k in range(8,19): add(I[k]+I[3]); add(I[7]-I[k])
    for k in range(19,28): add(I[k]); add(-I[k]-I[0],3.0)
    add(I[0],-1.0)                                   # (i)
    add(I[0]+I[1]+I[2]+I[3]-I[4],-1.0)               # (ii)
    add(I[4]+I[5]-I[0]+e,1.0)                        # (iii)
    add(I[4:8].sum(0)-I[0]-I[1]+e,2.0)               # (iv)
    return np.array(C),np.array(d)
C,d=lin()
P=np.poly1d([50,151,-43,-170,0,53,0]); Rp=np.poly1d([25,84,-1,-100,0,29,0]); lam=np.poly1d([.5,1.5])
objs={'4Q (claim <= 88)':(np.poly1d([1,0,-9]),248.0),'tr F P(S) (claim <= 164)':(lam*P,0.0),'tr F R(S) (claim <= 148)':(lam*Rp,0.0),'top value s1 (claim < 1.1)':None}
cost=np.poly1d([1,3,0,0])
cons=[{'type':'ineq','fun':lambda z:C@z+d,'jac':lambda z:C},
      {'type':'eq','fun':lambda z:np.array([cost(s_of(z)).sum()-8]),'jac':lambda z:(cost.deriv()(s_of(z))*sg)[None]},
      {'type':'eq','fun':lambda z:np.array([s_of(z).sum()+28]),'jac':lambda z:sg[None]}]
for name,o in objs.items():
    best=-1e9; ok=0
    if o is None: f=lambda z:-z[4]; g=lambda z:-np.eye(28)[4]
    else:
        q,c0=o; f=lambda z,q=q,c0=c0:-(q(s_of(z)).sum()+c0); dq=q.deriv(); g=lambda z,dq=dq:-(dq(s_of(z))*sg)
    for r in range(400):
        x=rng.uniform(1,3); u=np.sort(np.r_[x,rng.uniform(0,x,3)])[::-1]; v=np.sort(rng.uniform(0,1.2,4))[::-1]; z=np.r_[u,v,rng.uniform(-u[3],v[3],11),rng.uniform(0,(3-x)*rng.random(),9)]
        try: res=minimize(f,z,jac=g,constraints=cons,method='SLSQP',options=dict(maxiter=300,ftol=1e-11))
        except Exception: continue
        z=res.x; viol=max(-(C@z+d).min(),abs(cost(s_of(z)).sum()-8),abs(s_of(z).sum()+28))
        if viol<1e-7:
            ok+=1
            if -res.fun>best: best=-res.fun; zb=z
    print(name,'largest found',round(best,7),'from',ok,'converged starts; u',zb[:4].round(4),'v',zb[4:8].round(4),'e',round(zb[19:].sum(),4),flush=True)
