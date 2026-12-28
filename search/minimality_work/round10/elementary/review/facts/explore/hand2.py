from hand import *
def opt(fix,tries=60,seed=0):
    best=None; rng=np.random.default_rng(seed); b=[(1.4,1.9),(0,5),(.5,50),(0,1),(0,1),(.05,20),(0,5),(0,3),(0,5)]
    for k,v in fix.items(): b[k]=(v,v)
    for tr in range(tries):
        p0=np.array([1.65,.25,8.,.2,.3,1.,1.9,.3,1.85])*(1+.1*rng.normal(size=9))
        for k,v in fix.items(): p0[k]=v
        r=minimize(lambda p:coef(p)[0],p0,method='SLSQP',constraints=[dict(type='eq',fun=lambda p,i=i:coef(p)[i]) for i in (1,2,3,4)],bounds=b,options=dict(maxiter=500,ftol=1e-13))
        if r.success and max(abs(np.array(coef(r.x)[1:])))<1e-8 and (best is None or r.fun<best.fun): best=r
    return None if best is None else (best.fun,np.round(best.x,5))
N='a g m alpha beta n x y z'.split()
for fix in ({},{0:5/3},{0:1.65},{0:1.6},{0:5/3,3:.2},{0:5/3,3:.2,4:.3},{0:5/3,3:.2,4:.3,5:1.},{0:5/3,3:.2,4:.3,2:8.},{0:5/3,3:.2,5:1.},{0:5/3,5:1.,2:8.},{0:5/3,3:.2,4:.3,2:25/3},{0:5/3,3:.2,4:.3,2:9},{0:5/3,3:.2,4:.3,7:.3}):
    print({N[k]:round(v,4) for k,v in fix.items()},opt(fix),flush=True)
