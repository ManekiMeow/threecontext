"""Checks of C8-TWO / C8-THREE: exact polynomial identity (sympy) and random scan; plus C8-F, C1 and (PM) on the rlz.py rank-one cases."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np, sympy as sp
f,a,s=sp.symbols('f a s',positive=True); T=f**2+3; D=3*f+T*a
diff=2*f**2*(D+a)*(9+a**2)-(3*f-a)*(D**2+f**2*a**2); F=f**2
G=9+9*s-(F**2+3*F+3)*s**2+(F**2+5*F+3)*s**3
print("identity diff = 3 f^3 G(s=a/f):",sp.expand(diff.subs(a,f*s)-3*f**3*G)==0)
b1=3*f*a/D; m=(3*f*b1+b1**2)/(9+b1**2); print("m(b1) formula:",sp.simplify(m-f**2*a*(D+a)/(D**2+f**2*a**2))==0)
X=sp.symbols('X',positive=True); r=3*f/X; print("chi in X:",sp.simplify((3*f*r-r**2)/(9+r**2)-f**2*(X-1)/(X**2+f**2))==0)
# random scan of C8-THREE: solve C1 for the third neighbour, evaluate the largest c allowed by (PM) and by C8-F
rng=np.random.default_rng(0); N=4000000; worst=0
for _ in range(3):
    ff=rng.uniform(0,1.8,N); nu=rng.uniform(0,5/12,N); r1=rng.standard_cauchy(N)*rng.uniform(.05,3,N); r2=rng.standard_cauchy(N)*rng.uniform(.05,3,N)
    q=1-(3+r1*ff)/(9+r1**2)-(3+r2*ff)/(9+r2**2)      # (3+r3 f)/(9+r3^2) = q
    disc=ff**2-4*q*(9*q-3)
    for sg in (1,-1):
        r3=(ff+sg*np.sqrt(np.maximum(disc,0)))/(2*q)
        ok=(disc>0)&(np.abs(q)>1e-9)&(3+r1*ff>0)&(3+r2*ff>0)&(3+r3*ff>0)
        cm=1/(9+ff**2)
        for x,y in ((r1,r2),(r1,r3),(r2,r3)): cm=np.minimum(cm,(0.75+(nu-.25)*x*y)/((3+x*ff)*(3+y*ff)))
        worst=max(worst,cm[ok].max())
print("random scan n=3, nu<=5/12: max allowed c = %.9f  (1/12 = %.9f)"%(worst,1/12))
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
e=dict(C1=0,F=0,PM=-9,T2=-9,neg=0); cnt=0
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); Gm=R.V.conj().T@R.V; adj=np.abs(Gm)>1e-9; np.fill_diagonal(adj,False); c=R.c; sq=np.sqrt(np.maximum(c,0)); psi=R.psi
    for k in range(3):
        A=list(R.I[k])
        if len(A)!=10 or c[A].min()<1e-12: continue
        VA=R.V[:,A]; U_,sv,vh=np.linalg.svd(R.E@VA)
        if (sv>1e-8).sum()!=1: continue
        l=VA@vh[0].conj(); l=l-psi*(psi.conj()@l); l/=np.linalg.norm(l); h=R.E@l; lam=l.conj()@VA
        for Xk in range(3):
            if Xk==k: continue
            Xs=list(R.I[Xk])
            if c[Xs].min()<1e-12: continue
            nu=np.linalg.norm(R.Pi[Xk]@l)**2
            for x in Xs:
                N=[i for i in range(10) if adj[A[i],x]]; ph=2*(R.Pi[Xk]@h).conj()@R.V[:,x]; cnt+=1
                e['F']=max(e['F'],abs(ph)**2-(1-9*c[x]))
                e['C1']=max(e['C1'],abs(sum(c[A[i]]*(3+(lam[i]/sq[A[i]]*np.conj(ph/sq[x])).real) for i in N)-1))
                if len(N)<=3: e['T2']=max(e['T2'],c[x]-1/12)
                for i in N:
                    for j in N:
                        if i<j: e['PM']=max(e['PM'],(Gm[A[i],x]*np.conj(Gm[A[j],x])).real-(R.V[:,A[i]].conj()@R.Pi[Xk]@R.V[:,A[j]]).real)
                    if (Gm[A[i],x]).real<-1e-9: e['neg']+=1
print("rlz rank-one cases: events",cnt," C8-F excess %.1e, C1 err %.1e, (PM) excess %.1e, max(c-1/12) for n<=3 %.1e, negative overlaps %d"%(e['F'],e['C1'],e['PM'],e['T2'],e['neg']))
