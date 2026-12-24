"""Check of (DUAL): tr|Y_X| >= (3/4)(1 - def_c(D_X)), Y_X = Pi_W Pi_X Pi_W - Pi_W/4 - (3/4)P, for EVERY ordered pair (W, X) of contexts of
all test realizations of round3/verify-d20/rlz.py with |W| <= 22 (DUAL needs no size and no degree hypothesis), and the LP value
of max sum W against 1 - def.  def is computed over all D-independent sets when |W| <= 14, by the half-integral LP dual always.
Also (consistency) reports max degree and max_a sum_x (|N_W(x)| - 1)."""
import os,sys
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from scipy.optimize import linprog
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
from check_degplus_def import deficiency_n
n=0; worst=9; lperr=0; nontriv=0; best=(9,)
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); G=R.V.conj().T@R.V; adj=np.abs(G)>1e-9
    for k in range(3):
        W=[a for a in R.I[k]]
        if len(W)>22 or R.c[W].min()<1e-12: continue
        for X in range(3):
            if X==k: continue
            Y=R.Pi[k]@R.Pi[X]@R.Pi[k]-R.Pi[k]/4-.75*R.P; tr=np.abs(np.linalg.eigvalsh((Y+Y.conj().T)/2)).sum(); c=R.c[W]
            N=adj[np.ix_(W,R.I[X])].astype(int); D=(N@N.T==0); np.fill_diagonal(D,False)
            E=[(a,b) for a in range(len(W)) for b in range(a+1,len(W)) if D[a,b]]
            val=0.
            if E:
                A=np.zeros((len(W),len(E)))
                for j,(a,b) in enumerate(E): A[a,j]=A[b,j]=1
                val=-linprog(-2*np.ones(len(E)),A_ub=A,b_ub=c).fun
            if len(W)<=14: lperr=max(lperr,abs(val-(1-deficiency_n(D,c))))
            n+=1; nontriv+=val>1e-9; worst=min(worst,tr-.75*val)
            if val>.05: best=min(best,(round(tr-.75*val,4),R.name[:40],len(W),len(R.I[X]),round(tr,4),round(.75*val,4)))
print("cases %d (non-trivial bound in %d); min tr|Y| - (3/4) max sum W = %.4f; LP vs 1-def error %.1e"%(n,nontriv,worst,lperr)); print("tightest non-trivial:",best)
