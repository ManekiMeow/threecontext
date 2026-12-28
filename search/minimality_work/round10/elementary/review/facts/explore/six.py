"""Exploration only (numerical): is the six-cycle of section 10 already impossible without a fourth row, if the integrality of the degrees outside is used?"""
import sys; sys.path[:0]=['..']
import numpy as np, cvxpy as cp, warnings, time; warnings.filterwarnings('ignore')
from gramspace import *; from exact import *
sq=lambda v:E(v,v); f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i); psi={'psi':1}
ev={0:'C',1:'C',2:'C',3:'B',4:'B',5:'B'}; six=[(i,j) for i in range(3) for j in range(3,6) if j!=i+3]
conf=[add((1,{sq(f(i)):1}),*[(-1,{E(f(i),f(j)):1}) for j in (3,4,5)]) for i in range(3)]
S=Space(relations(ev,six)+conf); V=['psi']+[g(i) for i in range(6) for g in (f,P,T)]
names=set(); red={}
for i,a in enumerate(V):
    for b in V[:i+1]: red[E(a,b)]=S.reduce({E(a,b):1}); names|=set(red[E(a,b)])
one=E('psi','psi'); names=sorted(names,key=repr); x={k:cp.Variable() for k in names if k!=one}; x[one]=9.0
val=lambda form:sum(float(c)*x[k] for k,c in S.reduce(form).items())
G=cp.bmat([[val({E(a,b):1}) if red[E(a,b)] else 0.0 for b in V] for a in V])
s=lambda L,t:comb(*[(1,t(i)) for i in L]); X,Y,PX,PY,TX,TY=[s(L,t) for t in (f,P,T) for L in ((0,1,2),(3,4,5))]
e,v,c=val(ip(X,X)),val(ip(Y,Y)),val(ip(PX,PY)); m=lambda a,b:comb((1,a),(-1,b))
R,PR,TR=m(psi,X),m(psi,PX),m(psi,TX); Rc,PRc,TRc=m(psi,Y),m(psi,PY),m(psi,TY)
A=val(add((6,ip(R,R)),(-8,ip(PR,TR)))); B=val(add((6,ip(Rc,Rc)),(-8,ip(PRc,TRc))))
kap=lambda m,a:min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def C(a): d=9-v; u=9-e; cc=9-e-v+c; return 9*a*a+(2*a-1-kap(7,a))*d+(7-6*a)*u-4*cc
grid=np.linspace(.8,2.6,37)
def run(obj,con): p=cp.Problem(cp.Minimize(obj),[G>>0]+con); p.solve(solver=cp.CLARABEL); return p.value,p.status
if __name__=='__main__':
    print('free entries',len(names)); con0=[e>=2]
    print('min of -A (rows outside): must be <= 0',run(-A,con0+[B>=0])); 
    r=run(-A,con0+[B>=0]+[C(a)>=0 for a in grid]); print('with the integrality inequality',r,'e,v,c',e.value,v.value,c.value)
    r=run(-A,con0+[B>=0]+[C(a)>=0 for a in grid]+[A>=0]); print(r)
