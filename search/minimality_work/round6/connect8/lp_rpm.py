"""GUIDANCE: cutting-plane search for (p1,p2,p3), minimal p1+p2, with p1 A + p2 B + p3 C >= 3 on all admissible events,
A = alpha^2/nu, B = beta^2/kappa^2, C = alpha beta.  Admissible: C1, C2, normalisation, (PM), U<=1, frame bound.
cx=1 allows complex r (x+iy)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize, linprog
seed=int(sys.argv[1]); cx=int(sys.argv[2]); secs=float(sys.argv[3]); pts=[tuple(map(float,s.split(","))) for s in sys.argv[4:]]
rng=np.random.default_rng(seed)
def oracle(p,nu,k2,n,tries):
    I,J=np.triu_indices(n,1); best=(np.inf,None); m=n*(1+cx)
    def Q(v):
        x=v[:n]; y=v[n:2*n] if cx else np.zeros(n); f=v[m]; R2=x*x+y*y; ca=1/(9+R2)
        al=3*np.sum(ca*x)+f*np.sum(ca*R2); be=f-al
        return x,y,f,R2,ca,al,be
    def ob(v):
        x,y,f,R2,ca,al,be=Q(v); return p[0]*al*al/nu+p[1]*be*be/k2+p[2]*al*be
    def eq(v):
        x,y,f,R2,ca,al,be=Q(v); e=[np.sum(ca*(3+x*f))-1]
        if cx: e.append(np.sum(ca*y))
        return np.array(e)
    def iq(v):
        x,y,f,R2,ca,al,be=Q(v); c=1/(9+al*al/nu+be*be/k2+4*al*be)
        pm=0.75+(nu-.25)*(x[I]*x[J]+y[I]*y[J])+(nu+k2)*((x[I]-x[J])**2+(y[I]-y[J])**2)/4-c*((3+f*(x[I]+x[J])/2)**2+f*f*(y[I]+y[J])**2/4)
        U=np.sum(R2*ca); nine=n-U; sg=np.sum(ca*x)
        return np.concatenate([pm,[1-U,(9-nine)*(1-U)-9*sg*sg, 1/c-9]])
    for _ in range(tries):
        v0=np.concatenate([rng.normal(size=m)*rng.uniform(.1,3),[rng.uniform(0,2.5)]])
        s=minimize(ob,v0,constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],bounds=[(-40,40)]*m+[(0,30)],method='SLSQP',options={'maxiter':200})
        if np.abs(eq(s.x)).max()<1e-7 and iq(s.x).min()>-1e-7 and s.fun<best[0]:
            x,y,f,R2,ca,al,be=Q(s.x); best=(s.fun,(al*al/nu,be*be/k2,al*be),n,np.sort(x).round(3),round(f,3),round(1/(9+al*al/nu+be*be/k2+4*al*be),5))
    return best
t0=time.time()
for nuA,nuB in pts:
    nu=nuA; k2=4*nuB*(1-nuA-nuB)/(1-nuA); fr=k2/(1-nuA); cuts=[]; p=np.array([1.,1.,4.]); tr=2
    for it in range(40):
        res=[oracle(p,nu,k2,n,5 if it<12 else 9) for n in (2,3,4,5,6,7)]
        new=[r for r in res if r[1] is not None and r[0]<3-1e-6]
        if not new: break
        cuts+= [r[1] for r in new]
        lp=linprog([1,1,0],A_ub=[[-a,-b,-c] for a,b,c in cuts],b_ub=[-3]*len(cuts),bounds=[(0,60),(0,60),(-200,200)])
        if lp.status!=0: print("LP",lp.message); break
        p=lp.x; tr=p[0]+p[1]
        if tr>3.05 or time.time()-t0>secs: break
    worst=min(res,key=lambda r:r[0])
    print("nuX %.3f nuOther "%nuA+"%.3f"%nuB+" k2 %.3f (fr %.2f): min p1+p2 = %.4f %s p = %s  its %d cuts %d  worst now %.4f n=%s x=%s f=%s c=%s"%(k2,fr,tr,"GOOD" if (not new and tr<3) else "fail/unconverged",p.round(4),it,len(cuts),worst[0],worst[2] if worst[1] else None,worst[3] if worst[1] else None,worst[4] if worst[1] else None,worst[5] if worst[1] else None),flush=True)
    if time.time()-t0>secs: break
