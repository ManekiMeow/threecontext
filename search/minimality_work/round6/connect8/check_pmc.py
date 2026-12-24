"""C8-PMSUM for complex pairs. (1) step (i) for all F^2 < 3, d > F: three pairwise obtuse v_a = r_a + d have sum chi(r_a) < 0;
(2) per-event inequality (12c-1)(1/4-nu) <= |phi|^2 on the rlz.py rank-one cases with nu < 1/4 whose common-neighbour sums are non-negative."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
rng=np.random.default_rng(7); M=2500000; mx=-9; cnt=0
for sc in (3,6,12):
    F=np.sqrt(rng.uniform(1e-4,3,M)); d=F*(1+rng.exponential(.5,M)); r=[F*sc*rng.uniform(0,1,M)*np.exp(1j*rng.uniform(0,2*np.pi,M)) for _ in range(3)]
    chi=lambda r:(3*F*r.real-abs(r)**2)/(9+abs(r)**2); v=[x+d for x in r]
    ob=(np.real(v[0]*np.conj(v[1]))<0)&(np.real(v[0]*np.conj(v[2]))<0)&(np.real(v[1]*np.conj(v[2]))<0)
    S=(sum(chi(x) for x in r)/F**2)[ob]; cnt+=ob.sum(); mx=max(mx,S.max())
print("(1) max sum chi / F^2 over %d pairwise obtuse triples: %.4f (must be < 0)"%(cnt,mx))
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
ne=0; ex=-9; cases=0; sm=[]
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); cc=R.c; sq=np.sqrt(np.maximum(cc,0)); psi=R.psi; Gm=R.V.conj().T@R.V
    for k in range(3):
        Al=list(R.I[k])
        if len(Al)!=10 or cc[Al].min()<1e-12: continue
        VA=R.V[:,Al]; U_,sv,vh=np.linalg.svd(R.E@VA)
        if (sv>1e-8).sum()!=1: continue
        l=VA@vh[0].conj(); l=l-psi*(psi.conj()@l); l/=np.linalg.norm(l); h=R.E@l
        for Xk in range(3):
            if Xk==k: continue
            Xs=list(R.I[Xk]); 
            if cc[Xs].min()<1e-12: continue
            nu=np.linalg.norm(R.Pi[Xk]@l)**2; om=np.linalg.norm(2*R.Pi[Xk]@h)**2
            if nu>=.25: continue
            cases+=1; phi=2*(h.conj()@R.V[:,Xs]); ex=max(ex,((12*cc[Xs]-1)*(.25-nu)-abs(phi)**2).max()); ne+=len(Xs); sm.append((len(Xs),round(nu,6),round(om,6),round((12-len(Xs))*(.25-nu)-om,9)))
print("(2) %d cases, %d events, max of (12c-1)(1/4-nu)-|phi|^2 = %.1e; (|X|, nu, omega, (12-|X|)(1/4-nu)-omega): %s"%(cases,ne,ex,sorted(set(sm))))
