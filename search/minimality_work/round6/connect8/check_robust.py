"""Checks of C8-RPM and C8-ROBUST: (1) constants with interval arithmetic (mpmath iv); (2) RPM on all rank-one eight-plane test cases (nu = 0 and nu = 1,
including negative overlaps and complex ones); (3) random search for a counterexample to the event statement at omega <= 1/600; (4) RPM' algebra (sympy)."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np, sympy as sp
from mpmath import iv
iv.dps=30
w=iv.mpf(1)/600; Amin=iv.mpf(1)/4-w/2; Amax=iv.mpf(1)/4+w
m0=iv.mpf(9)/11*(1-w/Amin)-iv.mpf(3)/4; d=iv.sqrt(w)/Amin; Lam=4*m0/w
print("m0 in",m0," d in",d," Lambda = 4 m0/omega in",Lam)
R1=iv.mpf('149.8'); print("R1+81/R1 at 149.8 < Lambda:",(R1+81/R1).b<Lam.a)
t=9/(9+R1); print("t in",t," 33 omega in",33*w," n=3 bound below t:",(33*w).b<t.a)
low=(Amax/2)*(3*iv.sqrt(t/(2-t))+d)**2; Dterm=(w/4)*9*t/(1-t); print("(A/2)(..)^2 <=",low.b," D-term <=",Dterm.b," m0 >=",m0.a," contradiction:",(low+Dterm).b<m0.a)
print("n>=5: 9 omega/4 < m0:",(9*w/4).b<m0.a)
x1,y1,x2,y2,c,ph,nu,om=sp.symbols('x1 y1 x2 y2 c phi nu omega',real=True); s=sp.sqrt(c); ff=ph/s
RPM=sp.Rational(3,4)+(nu-sp.Rational(1,4))*(x1*x2+y1*y2)+om*((x1-x2)**2+(y1-y2)**2)/4-c*((3+ff*(x1+x2)/2)**2+ff**2*(y1+y2)**2/4)
A=sp.Rational(1,4)-nu+(ph**2+om)/2; RPM2=(om-ph**2)/4*(x1**2+y1**2+x2**2+y2**2)-A*(x1*x2+y1*y2)-3*s*ph*(x1+x2)-(9*c-sp.Rational(3,4))
print("RPM == RPM':",sp.simplify(sp.expand(RPM-RPM2))==0)
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
worst=-9; cnt=0; tcnt=0; wT=-9
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); Gm=R.V.conj().T@R.V; adj=np.abs(Gm)>1e-9; np.fill_diagonal(adj,False); cc=R.c; sq=np.sqrt(np.maximum(cc,0)); psi=R.psi
    for k in range(3):
        Al=list(R.I[k])
        if len(Al)!=10 or cc[Al].min()<1e-12: continue
        VA=R.V[:,Al]; U_,sv,vh=np.linalg.svd(R.E@VA)
        if (sv>1e-8).sum()!=1: continue
        l=VA@vh[0].conj(); l=l-psi*(psi.conj()@l); l/=np.linalg.norm(l); h=R.E@l; r=(l.conj()@VA)/sq[Al]
        for Xk in range(3):
            if Xk==k: continue
            Xs=list(R.I[Xk])
            if cc[Xs].min()<1e-12: continue
            v1=R.Pi[Xk]@l; v2=2*R.Pi[Xk]@h; n_=np.linalg.norm(v1)**2; om_=np.linalg.norm(v2)**2
            for x in Xs:
                f=(v2.conj()@R.V[:,x])/sq[x]; N=[i for i in range(10) if adj[Al[i],x]]
                for i in N:
                    for j in N:
                        if i<j:
                            lhs=cc[x]*abs(3+np.conj(f)*(r[i]+r[j])/2)**2; rhs=.75+(n_-.25)*(np.conj(r[i])*r[j]).real+om_*abs(r[i]-r[j])**2/4
                            worst=max(worst,lhs-rhs); cnt+=1
                # termwise bound Re T >= -(1/4) s_a s_a' |r_a-r_a'|^2 |phi|^2 at common neighbours
                for i in N:
                    for j in N:
                        if i<j:
                            T=(Gm[Al[i],x]*np.conj(Gm[Al[j],x])).real; lb=-.25*sq[Al[i]]*sq[Al[j]]*abs(r[i]-r[j])**2*abs(f)**2*cc[x]; wT=max(wT,lb-T); tcnt+=1
print("RPM on test cases: max(lhs-rhs) = %.2e over %d (pair, event) instances; termwise bound max violation %.2e (%d)"%(worst,cnt,wT,tcnt))
rng=np.random.default_rng(1); bad=0; tot=0; best=9
for n in (3,4,5,6):
    M=1500000; u=rng.dirichlet(np.full(n+1,.35),M)[:,:n]; th=rng.uniform(0,2*np.pi,(M,n)); om=1/600; nu=rng.uniform(0,om,M); ph2=rng.uniform(0,om,M); c=rng.uniform(1/11,1/9,M)
    r=3*np.sqrt(u/(1-u))*np.exp(1j*th); f=np.sqrt(ph2/c); c1=np.abs(((1-u)/9*(3+r.real*f[:,None])).sum(1)-1); ok=np.ones(M,bool)
    for i in range(n):
        for j in range(i+1,n):
            ok&=c*np.abs(3+f*(r[:,i]+r[:,j])/2)**2<=.75+(nu-.25)*(np.conj(r[:,i])*r[:,j]).real+om*np.abs(r[:,i]-r[:,j])**2/4
    tot+=M; best=min(best,c1[ok].min() if ok.any() else 9)
    print("  n=%d: configurations satisfying all pair inequalities %d; smallest |C1 defect| among them %s"%(n,ok.sum(),"%.3f"%c1[ok].min() if ok.any() else "none"))
