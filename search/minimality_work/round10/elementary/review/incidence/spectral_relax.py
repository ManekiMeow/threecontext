"""control of steps 3-6 of section 5: maximize over lists of numbers (not over subspaces) that satisfy only (4), the sum -e of the unmarked numbers and (C1), (C2), (C3)
 m_2 + 3e = tr S^2 - 9q + 3e   (claim: <= 3),     the largest number b (claim: < 1.1, root of 4b^2+8b^3/9=6 is 1.0980762),     -x_1 (claim: <= 3/2),     -(x_1+x_2) (claim: <= 2).
usage: spectral_relax.py SECONDS SEED"""
import sys,time,warnings,numpy as np; from scipy.optimize import minimize; warnings.filterwarnings('ignore')
T=float(sys.argv[1]) if len(sys.argv)>1 else 60; rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 1); t=time.time(); best={}; runs={}
p=lambda s:s*s*(s+3)
goal=dict(m2=lambda s,q:(s**2).sum()-9*q+3*(3+s[:q]).sum(),b=lambda s,q:s[-1],a=lambda s,q:-s[q],a2=lambda s,q:-(s[q]+s[q+1]))
while time.time()-t<T:
    for q in (0,1,2,3,5):
        for name,g in goal.items():
            n=18+q; s0=np.sort(np.concatenate([-3+rng.exponential(.4,q),rng.normal(size=18)*rng.choice([.2,.5,1])]))
            pos=lambda s,k:np.maximum(s[-k:],0).sum()
            cons=[dict(type='eq',fun=lambda s:p(s).sum()-6),dict(type='eq',fun=lambda s:s.sum()+3*q),dict(type='ineq',fun=lambda s:np.diff(s)),dict(type='ineq',fun=lambda s:s+3),
                  dict(type='ineq',fun=lambda s:np.array([pos(s,3)+(3+s[:q]).sum()+s[q],pos(s,6)+(3+s[:q]).sum()+s[q]+s[q+1],-s[-1]-s[q:q+3].sum()]))]
            r=minimize(lambda s:-g(s,q),s0,method='SLSQP',constraints=cons,options=dict(maxiter=300,ftol=1e-12)); s=r.x
            v=max(abs(p(s).sum()-6),abs(s.sum()+3*q),max(0,-min(c['fun'](s).min() for c in cons[2:])))
            if v<1e-7:
                runs[name]=runs.get(name,0)+1
                if g(s,q)>best.get((name,q),(-9,))[0]: best[name,q]=(g(s,q),np.round(s,4))
for k in sorted(best): print(k,'%.7f'%best[k][0],list(map(float,best[k][1])) if k[1]<2 else '')
print('feasible runs',runs)
