"""exact integer Gram matrix (events + psi) of a generic positive realization of sizes (10,12,14): round the free entries of the interior point, solve the linear equations exactly"""
import sys,json,numpy as np
from fractions import Fraction as Fr
from math import lcm
sys.path.insert(0,'.'); from ipm import *
J=json.load(open('big_1.json')); s0=J['sizes']; n=sum(s0); A=np.array([[bool(m>>j&1) for j in range(n)] for m in J['adj']])
st=np.cumsum([0]+s0); parts=[list(range(st[i],st[i+1])) for i in range(3)]; parts.sort(key=len); order=sum(parts,[]); sizes=tuple(map(len,parts)); A=A[np.ix_(order,order)]
R=full_red(sizes,A); t,up,y,_=R.margin(1e-7); x=R.x(y); P=R.P; print(sizes,'margin',t,'edges',len(P.E))
nv=P.nv; rows=[dict((k,Fr(int(v))) for k,v in r.items()) for r in P.eqA]; rhs=[Fr(int(b)) for b in P.eqb]
# exact elimination, pivots on the largest entries last (choose pivot = edge variables)
piv={}; 
for r,b in zip(rows,rhs):
    r=dict(r)
    for k in list(r):
        if k in piv:
            c=r.pop(k); pr,pb=piv[k]
            for q,v in pr.items(): r[q]=r.get(q,0)-c*v
            b-=c*pb
    # repeat until no pivot variable is left
    again=True
    while again:
        again=False
        for k in list(r):
            if k in piv and r[k]!=0:
                c=r.pop(k); pr,pb=piv[k]
                for q,v in pr.items(): r[q]=r.get(q,0)-c*v
                b-=c*pb; again=True
            elif r[k]==0: r.pop(k)
    if not r: assert b==0; continue
    k=max(r); c=r.pop(k); r={q:v/c for q,v in r.items()}; b/=c
    for q,(pr,pb) in list(piv.items()):
        if k in pr:
            c2=pr.pop(k)
            for z,v in r.items(): pr[z]=pr.get(z,0)-c2*v
            piv[q]=(pr,pb-c2*b)
    piv[k]=(r,b)
D=int(sys.argv[1]); X=[None]*nv
for k in range(nv):
    if k not in piv: X[k]=Fr(round(x[k]*D),D) if k else Fr(0)
for k,(r,b) in piv.items(): X[k]=b-sum(v*X[q] for q,v in r.items())
den=lcm(*(z.denominator for z in X)); G=[[0]*(n+1) for _ in range(n+1)]
for i in range(n): G[i][i]=G[i][n]=G[n][i]=int(X[1+i]*den)
for e,k in P.idx.items(): G[e[0]][e[1]]=G[e[1]][e[0]]=int(X[k]*den); assert X[k]!=0
G[n][n]=den
for i in range(n):
    c=int(np.searchsorted(np.cumsum(sizes),i,side='right'))
    for yy in range(3):
        if yy!=c: lo=sum(sizes[:yy]); assert sum(G[i][lo:lo+sizes[yy]])==G[i][i]
M=np.array([[float(Fr(G[i][j],den)) for j in range(n)] for i in range(n)]); w=np.linalg.eigvalsh(M); print('scale',den,'eigenvalues',w[:4],'negative entries p',min(G[i][i] for i in range(n)),'p max',max(G[i][i] for i in range(n))/den)
json.dump(dict(sizes=sizes,gram=G),open('case.json','w'))
