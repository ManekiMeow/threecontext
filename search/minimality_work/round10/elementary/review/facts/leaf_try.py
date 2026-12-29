import numpy as np, time
from real import *
ctx,F=h33(); n=33
# split the B-event 9 into three: 9 sees both of its two C-neighbours, 33 only the first, 34 only the second
E=[(i,j) for i in range(33) for j in range(i+1,33) if abs(F[i,j])>1e-9]; N=lambda v:[j for e in E for j in e if v in e and j!=v]
b=9; nc=[v for v in N(b) if v in ctx[2]]; na=[v for v in N(b) if v in ctx[0]]; print('C-neighbours',nc,'A-neighbours',na)
for case in ('both','one'):
    ex=[33,34] if case=='both' else [33]; c2=[ctx[0],ctx[1]+ex,ctx[2]]; E2=E+[(a,x) for a in na for x in ex]+[(nc[k],x) for k,x in enumerate(ex)]
    m=33+len(ex); W=np.zeros((m,m)); 
    for x in ex: W[x,x]=1
    t=time.time(); R=sdp(c2,E2,W); print(case,'time %.1f'%(time.time()-t)); 
    if R: G=R[1]; print('p of the leaves',[G[x,x] for x in ex],'p of their neighbours',[G[c,c] for c in nc],'dimension',check(R,1e-6)); phi=lambda y:y*(1-9*y)/(1-5*y); print('bound',[phi(G[c,c]) for c in nc])
