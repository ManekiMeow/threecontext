"""Exact counting certificate: integer multipliers of the counting rows (only frequencies) whose sum has no positive coefficient and a negative one on every type of KEEP that counting excludes.
usage: countcert.py MODEL KEEP.txt SUPP.txt OUT.json"""
import json; from red import *; from fractions import Fraction as Fr; from math import lcm; from scipy.optimize import linprog
from zeros import vanish
name,keep,supp,out=sys.argv[1:5]; m=load(name); K=[int(x) for x in open(keep).read().split()]; L={int(x) for x in open(supp).read().split()}; t=time.time(); okP=np.array([x.replace('.py:apply','').replace('.py','') not in ALWAYS and x.replace('.py','') not in ALWAYS for x in m.tags['pos']]); z,_=vanish(m,set(K)); print('zero variables',int(z.sum()),'%.0fs'%(time.time()-t),flush=True)
cnt=np.zeros(m.n,bool); cnt[list(m.types)]=True
for k,i in m.ids.items():
    if k[0]=='through' and k[3]==0: cnt[i]=True
cnt&=~z; bad=(~cnt&~z).astype(float); E,P=abs(m.E).sign(),abs(m.P).sign(); re=np.flatnonzero((E@bad==0)&(E@cnt.astype(float)>0)); rp=np.flatnonzero((P@bad==0)&(P@cnt.astype(float)>0)&okP); V=np.flatnonzero(cnt); ix=-np.ones(m.n,int); ix[V]=np.arange(len(V)); single=np.array([len(set(m.P.indices[m.P.indptr[i]:m.P.indptr[i+1]][m.P.data[m.P.indptr[i]:m.P.indptr[i+1]]!=0]))==1 for i in rp]); rp=rp[~single]
print('counting rows',len(re),len(rp),'variables',len(V),flush=True); A,B=m.E[re][:,V].tocsr(),m.P[rp][:,V].tocsr(); n=len(V)
r=linprog(np.concatenate([np.zeros(n),-np.ones(n)]),A_ub=sparse.vstack([sparse.hstack([-B,sparse.csr_matrix((len(rp),n))]),sparse.hstack([-sparse.identity(n),sparse.identity(n)])]),b_ub=np.zeros(len(rp)+n),A_eq=sparse.hstack([A,sparse.csr_matrix((len(re),n))]),b_eq=np.zeros(len(re)),bounds=[(0,None)]*n+[(0,1)]*n,method='highs'); s=r.x[n:]>1e-7
drop=[int(k) for k in K if not z[k] and k not in L]; assert all(not s[ix[k]] for k in drop) and all(s[ix[k]] for k in L); print('support',int(s.sum()),'of',n,'types to exclude',len(drop),'%.0fs'%(time.time()-t),flush=True)
# c = A'y + B'q, c=0 on the support, c<=0 elsewhere, c<=-1 on the types to exclude; smallest sum of |y|+q
M=sparse.hstack([A.T,-A.T,B.T]).tocsr(); u=np.zeros(n); u[[ix[k] for k in drop]]=-1; f=linprog(np.ones(M.shape[1]),A_ub=M[~s],b_ub=u[~s],A_eq=M[s],b_eq=np.zeros(int(s.sum())),bounds=(0,None),method='highs-ds'); print(f.status,f.message,'nonzero',int((f.x>1e-9).sum()),'%.0fs'%(time.time()-t),flush=True)
a,b=len(re),len(rp); y=f.x[:a]-f.x[a:2*a]; q=f.x[2*a:]; Q=[Fr(float(v)).limit_denominator(5000) if abs(v)>1e-9 else Fr(0) for v in np.concatenate([y,q])]; d=1
for v in Q: d=lcm(d,v.denominator)
I=[int(v*d) for v in Q]; res={}
for X,rows,off in ((A,re,0),(B,rp,a)):
    for i in range(X.shape[0]):
        if I[off+i]:
            for j in range(X.indptr[i],X.indptr[i+1]): c=int(X.data[j]); assert c==X.data[j]; k=int(V[X.indices[j]]); res[k]=res.get(k,0)+I[off+i]*c
neg={k for k,v in res.items() if v<0}; print('common denominator',d,'positive coefficients',sum(v>0 for v in res.values()),'negative on',len(neg),'covers all',set(drop)<=neg,'multipliers',sum(1 for v in I if v),max(map(abs,I)))
assert all(v<=0 for v in res.values()) and set(drop)<=neg; json.dump(dict(equalities={int(re[i]):I[i] for i in range(a) if I[i]},nonnegative={int(rp[i]):I[a+i] for i in range(b) if I[a+i]}),open(out,'w')); print('exact, written %.0fs'%(time.time()-t))
