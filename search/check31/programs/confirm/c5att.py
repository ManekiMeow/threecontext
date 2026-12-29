"""attack on C5 (any sizes): maximize 38p(S)+33p_c+5.12 sum binom(h_z,2)p_z over maximal triangle-free graphs near the (10,12,14) realization and over the whole spectrahedron of each graph"""
import sys,json,time,numpy as np
from math import comb
sys.path.insert(0,'.'); from ipm import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time()
J=json.load(open('big_1.json')); s0=J['sizes']; n=sum(s0); A=np.array([[bool(m>>j&1) for j in range(n)] for m in J['adj']]); st=np.cumsum([0]+s0); ctx=[list(range(st[i],st[i+1])) for i in range(3)]; of=[next(k for k,c in enumerate(ctx) if i in c) for i in range(n)]
cross=[(i,j) for i in range(n) for j in range(i) if of[i]!=of[j]]
def mv(A):
    B=A.copy(); E=[e for e in cross if A[e]]
    for q in rng.integers(len(E),size=rng.integers(1,4)): i,j=E[q]; B[i,j]=B[j,i]=False
    for q in rng.permutation(len(cross)):
        i,j=cross[q]
        if not B[i,j] and not (B[i]&B[j]).any(): B[i,j]=B[j,i]=True
    return B
def val(A):
    R=full_red(tuple(s0),A); t,up,y,_=R.margin(2e-6)
    if t<1e-6: return None
    best=(-1,)
    for i in range(n):
        for Y in range(3):
            if Y==of[i]: continue
            S=[j for j in ctx[Y] if A[i,j]]
            if len(S)!=3: continue
            o=np.zeros(R.P.nv); o[1+i]+=33
            for q in S: o[1+q]+=38
            for z in ctx[of[i]]:
                h=int(A[z][S].sum())
                if z!=i and h>=2: o[1+z]+=5.12*comb(h,2)
            v,u,_,_=R.maximize(o,y,0.0,tol=2e-2); best=max(best,(float(v),float(u),i,Y,s0))
    return best
cur=val(A); best=cur; k=f=0; temp=.05
while time.time()-t0<T:
    B=mv(A); k+=1; w=val(B)
    if w is None: continue
    f+=1
    if w[0]>cur[0] or rng.random()<np.exp((w[0]-cur[0])/temp): A,cur=B,w
    best=max(best,w); temp=max(temp*.99,.004)
print('graphs',k,'feasible',f,'largest value (lower, upper, event, context)',tuple(round(x,4) if isinstance(x,float) else x for x in best[:4]),'claim <= 16')
