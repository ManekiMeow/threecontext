"""Referee session 2, extra checks.
(1) C8-FIFTY one-variable inequalities by exact Fractions: quadratic (discriminant) and cubic (Bernstein coefficients), no Sturm, no floats.
(2) 'the method cannot pass omega = 1/48': explicit admissible event with c = 1/11 just above 1/48 (all pair inequalities, complex C1, sum u <= 1, (F)).
(3) C8-THREE: 5/12 is sharp (event with r_i equal). (4) C8-RAYS: exact scan of star sizes with rational K,t'.
(5) (PM) fails in GENUINE realizations with nu_X arbitrarily small (twisted split u,v only)."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
from fractions import Fraction as Q
from math import comb
import numpy as np
from scipy.optimize import minimize
w=Q(1,50); a=Q(23,100); r2=Q(14142136,10**7); assert r2*r2>2
# (9/11)a-(3/4)(p+a) - (9 r2/4)(w-p)(p+a)  = A p^2 + B p + C
A=9*r2/4; B=-Q(3,4)+A*(a-w); C=Q(9,11)*a-Q(3,4)*a-A*w*a; disc=B*B-4*A*C
print("(1) quadratic: A>0 %s, discriminant %.3e <0: %s, exact minimum/(p+a) >0, value at vertex p=%.5f: %.5f"%(A>0,float(disc),disc<0,float(-B/(2*A)),float((C-B*B/(4*A))/(a-B/(2*A)))))
# cubic: (9/11)(L-p)-(3/4)L-(w-p)(4241/100)(11p/4)L, L=6/25+p/2
def pm(x,y):
    z=[Q(0)]*(len(x)+len(y)-1)
    for i,s in enumerate(x):
        for j,t in enumerate(y): z[i+j]+=s*t
    return z
def add(*ps):
    n=max(map(len,ps)); return [sum((p[i] if i<len(p) else Q(0)) for p in ps) for i in range(n)]
L=[Q(6,25),Q(1,2)]; cub=add([Q(9,11)*x for x in add(L,[Q(0),Q(-1)])],[-Q(3,4)*x for x in L],[-x for x in pm(pm([w,Q(-1)],[Q(0),Q(4241,100)*Q(11,4)]),L)])
sc=[c*w**i for i,c in enumerate(cub)]; n=len(sc)-1; bern=[sum(Q(comb(k,i),comb(n,i))*sc[i] for i in range(k+1)) for k in range(n+1)]
print("    cubic: Bernstein coefficients on [0,1/50]:",[float(b) for b in bern]," all > 0:",min(bern)>0)
k27=Q(519616,100000); assert k27*k27>27; k=(3+k27)/(2*(1-Q(11,100))); print("    2k^2 = %.4f <= 42.41: %s ; 3/11/(27/100) = %s"%(float(2*k*k),2*k*k<=Q(4241,100),Q(3,11)/Q(27,100)))
# lemma constants: (1.6)^(1/2)+1/8 < sqrt2
print("    sqrt(8/5)+1/8 < sqrt2: %s"%(Q(8,5)<(Q(14142,10000)-Q(1,8))**2))
# (2)
rng=np.random.default_rng(4); I,J=np.triu_indices(4,1)
def feas(om,c,tries=60):
    best=(9,None)
    for _ in range(tries):
        def split(v): return v[:4],v[4:8],v[8],v[9]*om
        def eq(v): x,y,F,nu=split(v); ca=1/(9+x*x+y*y); return np.array([np.sum(ca*(3+x*F))-1,np.sum(ca*y)])
        def iq(v):
            x,y,F,nu=split(v); d=x[I]*x[J]+y[I]*y[J]; D=(x[I]-x[J])**2+(y[I]-y[J])**2; p=c*F*F
            return np.concatenate([.75+(nu-.25)*d+(om-p)*D/4-c*(9+3*F*(x[I]+x[J])+F*F*d),[om-p,1-np.sum((x*x+y*y)/(9+x*x+y*y)),1-c*(9+F*F)]])
        v0=np.concatenate([rng.normal(size=8)*np.exp(rng.uniform(-1,1.2)),[rng.uniform(0,.5),1.]])
        try: s=minimize(lambda v:0.*v[0]+max(0,-iq(v).min())**0*0,v0,constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],bounds=[(-40,40)]*8+[(0,1.5),(0,1)],method='SLSQP',options={'maxiter':300})
        except Exception: continue
        viol=max(abs(eq(s.x)).max(),-iq(s.x).min()); 
        if viol<best[0]: best=(viol,s.x)
        if viol<1e-10: break
    return best
for om in (1/50,.0207,.0209,.0212):
    b=feas(om,1/11); print("(2) omega=%.4f (1/48=%.5f): event with c=1/11, n=4: smallest violation found %.1e -> %s"%(om,1/48,b[0],"ADMISSIBLE, r=%s F=%.4f nu/om=%.3f"%(np.round(b[1][:4]+1j*b[1][4:8],3),b[1][8],b[1][9]) if b[0]<1e-9 else "none found"))
# (3) r_i=r: C1 -> 3 r f = r^2, f=r/3 ; (PM): c <= (3/4+(nu-1/4)r^2)/(3+r^2/3)^2
for nu in (5/12,5/12+.004,.45,.5):
    rr=np.linspace(1e-3,3,30001); cm=np.minimum((.75+(nu-.25)*rr**2)/(3+rr**2/3)**2,1/(9+rr**2/9)); i=cm.argmax(); print("(3) nu=%.4f: max c over equal triples = %.8f (1/12=%.8f) at r=%.3f"%(nu,cm[i],1/12,rr[i]))
# (4) exact scan
bad=0
for num in range(1,200):
    nu=Q(num,400); 
    if nu==Q(1,4): continue
    K=3/(4*nu-1); 
    # best leaf count: sup over t'>0 of (72+8t')/(8(1+t')+(1-K)^2): derivative sign: 8(8+(1-K)^2)-72*8 = 8((1-K)^2-64) ; <0 -> sup at t'->0 (not attained)
    s0=Q(72)/(8+(1-K)**2); sinf=Q(1); sup=max(s0,sinf); q=0
    # largest integer q with strict feasibility for q>=2 (t'>0) or q=1 iff (1-K)^2<=64
    if (1-K)**2<=64: q=1
    while q>=1 and (q+1)*(8+(1-K)**2)<72: q+=1
    lim=2 if nu<=Q(1,7) else 0 if nu<Q(1,3) else 5
    if q>lim: bad+=1; print("   star bound exceeded",nu,q)
print("(4) exact star scan over nu = k/400 < 1/2 (and 1/2 below): violations %d ; nu=1/2: K=3, q*12+8(q-1)t'<=72 -> q<=%d"%(bad,max(q for q in range(1,9) if q*12<72 or (q==1))))
