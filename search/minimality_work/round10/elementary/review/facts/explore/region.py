"""Exploration only: the region of (e,v,c) left for the six-cycle without the fourth row, with the inequalities for the outside rows (A), outside columns (B), the integrality inequality (K)."""
from six import *
def rng(con,name=''):
    out=[]
    for nm,o in (('e',e),('v',v),('v-e',v-e),('c',c),('2e+v',2*e+v)):
        r=[]
        for sg in (1,-1):
            p=cp.Problem(cp.Minimize(sg*o),[G>>0]+con); p.solve(solver=cp.CLARABEL); r.append(sg*p.value if p.value is not None else None)
        out.append((nm,[None if z is None else round(float(z),4) for z in r]))
    print(name,out,flush=True)
t=lambda i:val({sq(f(i)):1})
cap=[t(i)<=1 for i in (3,4,5)]+[t(i)<=14/15 for i in (0,1,2)]+[e>=2]; K=[C(a)>=0 for a in grid]
rng(cap,'caps only'); rng(cap+[A>=0],'caps, A'); rng(cap+K,'caps, K'); rng(cap+K+[A>=0],'caps, A, K'); rng(cap+K+[A>=0,B>=0],'caps, A, B, K')
