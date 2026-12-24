"""Referee: adversarial optimisation against C8-FIFTY, C8-PMSUM, C8-THREE and the Radon lemma V <= 9 sqrt2 (own code, not the agent's).
Abstract event = (nu, omega, p, c, r_1..r_n complex) with the necessary conditions that the proofs use; the optimiser tries to violate the conclusion.
Usage: ref_adversary.py <mode> <seconds> <seed>; modes: fifty, pmsum, three, V"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
mode=sys.argv[1]; secs=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); t0=time.time()
def run(fun,cons,v0,bounds):
    try: return minimize(fun,v0,constraints=cons,bounds=bounds,method='SLSQP',options={'maxiter':500,'ftol':1e-13})
    except Exception: return None
best={}
if mode=="fifty":
    # maximise c subject to omega <= om0, nu <= omega, p <= omega, RPM, C1 (complex), sum u <= 1, F^2 <= 1/c - 9
    for om0 in (0.02,0.0205,0.03):
        for n in (2,3,4,5,6): best[(om0,n)]=(-1,None)
    keys=list(best); it=0; cnt={k:0 for k in keys}
    while time.time()-t0<secs:
        om0,n=keys[it%len(keys)]; it+=1; I,J=np.triu_indices(n,1)
        def un(v): x=v[:n]; y=v[n:2*n]; F=v[2*n]; nu=v[2*n+1]*om0; c=v[2*n+2]; return x,y,F,nu,c,x*x+y*y
        def eq(v): x,y,F,nu,c,R=un(v); ca=1/(9+R); return np.array([np.sum(ca*(3+x*F))-1,F*np.sum(ca*y)])
        def iq(v):
            x,y,F,nu,c,R=un(v); p=c*F*F; dot=x[I]*x[J]+y[I]*y[J]; D2=(x[I]-x[J])**2+(y[I]-y[J])**2
            L=c*(9+3*F*(x[I]+x[J])+F*F*dot); return np.concatenate([.75+(nu-.25)*dot+(om0-p)*D2/4-L,[om0-p,1-np.sum(R/(9+R)),1-c*(9+F*F)]])
        v0=np.concatenate([rng.normal(size=2*n)*np.exp(rng.uniform(-2.5,2)),[rng.uniform(0,.45),rng.uniform(),rng.uniform(.05,.11)]])
        s=run(lambda v:-v[2*n+2],[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],v0,[(-80,80)]*(2*n)+[(0,1.8),(0,1),(1e-3,1/9)])
        if s is None: continue
        if np.abs(eq(s.x)).max()<1e-9 and iq(s.x).min()>-1e-9:
            cnt[(om0,n)]+=1
            if -s.fun>best[(om0,n)][0]: best[(om0,n)]=(-s.fun,s.x)
    print("C8-FIFTY: largest c_x compatible with the pair inequalities (1/11 = %.6f, 1/12 = %.6f)"%(1/11,1/12))
    for k in keys: print("  omega=%.4f n=%d: max c = %.6f  (%d feasible optima)  %s"%(k[0],k[1],best[k][0],cnt[k],"< 1/11" if best[k][0]<1/11 else ">= 1/11"))
if mode=="pmsum":
    for n in (3,4,5): best[n]=(-9,None)
    it=0; cnt={n:0 for n in best}
    while time.time()-t0<secs:
        n=(3,4,5)[it%3]; it+=1; I,J=np.triu_indices(n,1)
        def un(v): x=v[:n]; y=v[n:2*n]; F=v[2*n]; nu=v[2*n+1]; c=v[2*n+2]; return x,y,F,nu,c,x*x+y*y
        def eq(v): x,y,F,nu,c,R=un(v); ca=1/(9+R); return np.array([np.sum(ca*(3+x*F))-1,F*np.sum(ca*y)])
        def iq(v):
            x,y,F,nu,c,R=un(v); dot=x[I]*x[J]+y[I]*y[J]; L=c*(9+3*F*(x[I]+x[J])+F*F*dot); return np.concatenate([.75+(nu-.25)*dot-L,[1-np.sum(R/(9+R)),1-c*(9+F*F)]])
        obj=lambda v:-((12*v[2*n+2]-1)*(.25-v[2*n+1])-v[2*n+2]*v[2*n]**2)
        v0=np.concatenate([rng.normal(size=2*n)*np.exp(rng.uniform(-2,2)),[rng.uniform(0,1.7),rng.uniform(0,.24),rng.uniform(.05,.11)]])
        s=run(obj,[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],v0,[(-80,80)]*(2*n)+[(0,1.8),(0,.2499),(1e-3,1/9)])
        if s is None: continue
        if np.abs(eq(s.x)).max()<1e-9 and iq(s.x).min()>-1e-9:
            cnt[n]+=1
            if -s.fun>best[n][0]: best[n]=(-s.fun,s.x)
    print("C8-PMSUM: max of (12c-1)(1/4-nu) - |phi|^2 (claimed <= 0):"); [print("  n=%d: %.3e (%d feasible optima) at F=%.3f nu=%.3f c=%.5f"%(n,best[n][0],cnt[n],*best[n][1][2*n:2*n+3])) for n in best if best[n][1] is not None]
if mode=="three":
    b=(-1,None); cn=0; b2=(-1,None)
    while time.time()-t0<secs:
        for numax in (5/12,.6):
            def eq(v): return np.array([np.sum((3+v[:3]*v[3])/(9+v[:3]**2))-1])
            def iq(v):
                r=v[:3]; F,nu,c=v[3:]; q=[.75+(nu-.25)*r[i]*r[j]-c*(3+r[i]*F)*(3+r[j]*F) for i,j in ((0,1),(0,2),(1,2))]; return np.array(q+list(3+r*F)+[1-c*(9+F*F)])
            v0=np.concatenate([rng.normal(size=3)*np.exp(rng.uniform(-2,2.5)),[rng.uniform(0,1.7),rng.uniform(0,numax),rng.uniform(.05,.11)]])
            s=run(lambda v:-v[5],[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],v0,[(-200,200)]*3+[(0,3),(0,numax),(1e-3,1/9)])
            if s is None or abs(eq(s.x))[0]>1e-9 or iq(s.x).min()<-1e-9: continue
            cn+=1
            if numax<.5 and -s.fun>b[0]: b=(-s.fun,s.x)
            if numax>.5 and -s.fun>b2[0]: b2=(-s.fun,s.x)
    print("C8-THREE: max c for n=3, nu<=5/12: %.9f (1/12 = %.9f) at"%(b[0],1/12),b[1].round(4)," ; for nu<=0.6: %.6f at"%b2[0],b2[1].round(4)," (%d feasible optima)"%cn)
if mode=="V":
    def V(v):
        u=np.abs(v[:4]); u=u/ max(1,u.sum()) if u.sum()>1 else u; u=np.clip(u,0,1-1e-12); r=3*np.sqrt(u/(1-u))*np.exp(1j*v[4:8]); M=np.array([r.real,r.imag,np.ones(4)]); lam=np.linalg.svd(M)[2][-1]
        al=np.maximum(lam,0); be=np.maximum(-lam,0)
        if al.sum()<1e-12 or be.sum()<1e-12: return 0.
        al/=al.sum(); be/=be.sum(); m=(al*r).sum(); R=abs(r)**2; return float((al*R).sum()+(be*R).sum()-2*abs(m)**2)
    bv=0; arg=None
    while time.time()-t0<secs:
        e=10**rng.uniform(-4,-.2); q=rng.dirichlet([1,1,1]); v0=np.concatenate([[1-e],e*q,rng.uniform(0,2*np.pi,4)])
        s=minimize(lambda v:-V(v),v0,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-10})
        if -s.fun>bv: bv=-s.fun; arg=s.x
    u=np.abs(arg[:4]); u=u/max(1,u.sum()); print("V lemma: max V found %.6f (9 sqrt2 = %.6f), u ="%(bv,9*2**.5),u.round(6)," angles",(arg[4:8]%(2*np.pi)).round(3))
