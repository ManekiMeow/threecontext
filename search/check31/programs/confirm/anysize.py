"""facts stated for any sizes, on the graph of the new realization (10,12,14): maxima over the whole spectrahedron of that graph"""
import sys,json,time,numpy as np
from math import comb
sys.path.insert(0,'.'); from ipm import *
t0=time.time(); J=json.load(open('big_1.json')); s0=J['sizes']; n=sum(s0); A=np.array([[bool(m>>j&1) for j in range(n)] for m in J['adj']]); st=np.cumsum([0]+s0); ctx=[list(range(st[i],st[i+1])) for i in range(3)]; of=[next(k for k,c in enumerate(ctx) if i in c) for i in range(n)]
R=full_red(tuple(s0),A); t,up,y,_=R.margin(1e-6); P=R.P
def mx(w):
    o=np.zeros(P.nv)
    for i,c in w.items(): o[1+i]+=c
    v,u,_,_=R.maximize(o,y,0.0,tol=2e-3*sum(abs(c) for c in w.values())*.1); return float(v),float(u)
L=lambda i,Y:{j for j in ctx[Y] if A[i,j]}
best5=(-1,);best2=(-1,);n3=0
for i in range(n):
    for Y in range(3):
        if Y==of[i]: continue
        S=L(i,Y)
        if len(S)!=3 or time.time()-t0>60: continue
        n3+=1; w={i:33.0}
        for q in S: w[q]=w.get(q,0)+38
        for z in ctx[of[i]]:
            h=len(L(z,Y)&S)
            if z!=i and h>=2: w[z]=w.get(z,0)+5.12*comb(h,2)
        v,u=mx(w); best5=max(best5,(v,u,i,Y)); v,u=mx({i:1.0}); best2=max(best2,(v,u,i,Y))
print('events with exactly three neighbours in a context:',n3,'| C5: claim <= 16, largest',best5,'| C2: claim p <= .1109375, largest',best2)
ten=[k for k in range(3) if s0[k]==10][0]; O=[k for k in range(3) if k!=ten]; one=[]
for a in range(10):
    for b in range(a):
        x,z=ctx[ten][a],ctx[ten][b]; pr=[tuple(sorted((len(L(x,Y)-L(z,Y)),len(L(z,Y)-L(x,Y))))) for Y in O]
        k=pr.count((0,1)); e=pr.count((1,1))
        if k or e==2: one.append((k,e,x,z,mx({x:1.0,z:1.0})))
print('one-step pairs or double exchanges in the ten:',one,'(claims .16, .146, .185)',round(time.time()-t0),'s')
def bes():      # C1: p <= 1/(1/x+1/y+1/(1-x-y)) at the interior point itself
    x=R.x(y); p=np.array([x[1+i] for i in range(n)]); r=[]
    for i in range(n):
        a,b=[sum(p[j] for j in L(i,Y)) for Y in range(3) if Y!=of[i]]; r.append(p[i]*(1/a+1/b+1/(1-a-b)))
    return max(r)
print('C1: largest ratio p_i (1/x+1/y+1/z) at the interior point (claim <= 1):',bes())
