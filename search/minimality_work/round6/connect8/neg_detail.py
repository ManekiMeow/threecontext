"""Where do negative (or non-real) A-X overlaps occur in the rank-one eight-plane test cases?  (hypothesis (PM) is NOT automatic)"""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); Gm=R.V.conj().T@R.V; adj=np.abs(Gm)>1e-9; np.fill_diagonal(adj,False); c=R.c; psi=R.psi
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
            nu=np.linalg.norm(R.Pi[Xk]@l)**2; w=2*R.Pi[Xk]@h-R.Pi[Xk]@l; npm=0; mx=0; neg=[]
            for x in Xs:
                N=[i for i in range(10) if adj[A[i],x]]
                for i in N:
                    if Gm[A[i],x].real<-1e-9: neg.append((i,Xs.index(x),round(Gm[A[i],x].real,3),round(c[x],4),round(1-9*c[A[i]],3)))
                    for j in N:
                        if i<j:
                            d=(Gm[A[i],x]*np.conj(Gm[A[j],x])).real-(R.V[:,A[i]].conj()@R.Pi[Xk]@R.V[:,A[j]]).real
                            if d>1e-9: npm+=1; mx=max(mx,d)
            print("%-42s |X|=%d nu=%.3f |w|=%.1e  negative edges %d  (PM) violations %d (max %.2e)"%(R.name,len(Xs),nu,np.linalg.norm(w),len(neg),npm,mx),neg[:4])
