"""Numerical attempts to violate the local inequalities (independent of the certificates): the Gram matrix is a free positive semidefinite matrix subject to the relations only.
Every feasible Gram matrix comes from vectors and projections with all hypotheses of the lemma, so the optimum printed is the exact extreme value under these hypotheses."""
import numpy as np, cvxpy as cp, warnings, sys; warnings.filterwarnings('ignore'); from gramspace import *; from exact import *
def solve(V,R,obj,sense,extra=lambda e:[],solver=cp.CLARABEL):
    """entries reduced by the relations; obj: form; returns the optimum"""
    S=Space(R); names=set(); red={}
    for i,a in enumerate(V):
        for b in V[:i+1]: red[E(a,b)]=S.reduce({E(a,b):1}); names|=set(red[E(a,b)])
    names=sorted(names,key=repr); one=E('psi','psi'); x={k:cp.Variable() for k in names if k!=one}; x[one]=9.0       # |psi|^2=9
    ev=lambda f:sum(float(c)*x[k] for k,c in S.reduce(f).items())
    G=cp.bmat([[ev({E(a,b):1}) if red[E(a,b)] else 0.0 for b in V] for a in V]); P=cp.Problem((cp.Maximize if sense>0 else cp.Minimize)(ev(obj)),[G>>0]+extra(ev)); P.solve(solver=solver); return P.value,P.status
sq=lambda v:E(v,v); f=lambda i:('f',i); P_=lambda i:('P',i); T=lambda i:('T',i); psi={'psi':1}
which=sys.argv[1:] or ['one','path','two','three']
if 'one' in which:
    v=solve(['psi',f(0),P_(0),T(0)],relations({0:'C'},[]),{sq(f(0)):1},1); print('Lemma 1.1: maximum of 9p',v)
if 'path' in which:
    R=relations({0:'C',1:'C'},[]); V=['psi']+[g(i) for i in (0,1) for g in (f,P_,T)]; o={sq(f(0)):1,sq(f(1)):1}
    print('two events of a context, no condition: maximum of 9(p+p\')',solve(V,R,o,1)); v=solve(V,R+[{E(P_(0),T(1)):1}],o,1); print('no path i-Y-Z-j: maximum of 9(p+p\') =',v,' bound 8/5; p+p\' <=',v[0]/9,'< 8/45 =',8/45)
    v=solve(V,R+[{E(P_(0),T(1)):1},{E(P_(1),T(0)):1}],o,1); print('no path in both orders:',v)
    v=solve(V,R+[{E(P_(0),P_(1)):1},{E(T(0),T(1)):1}],{sq(f(0)):9,sq(f(1)):1},1); print('no common neighbours (distance >= 3): maximum of 9(9p+p\') =',v,' bound 9')
if 'two' in which:
    ev={'x':'C','y':'C','b':'B','e':'B'}; R=relations(ev,[('x','e'),('y','b'),('y','e')])+[{E(f('x'),f('b')):1,E(f('x'),f('e')):1,sq(f('x')):-1},{E(f('y'),f('b')):1,E(f('y'),f('e')):1,sq(f('y')):-1}]
    V=['psi']+[g(i) for i in ev for g in (f,P_,T)]; d={sq(f('x')):1,sq(f('y')):1}; u={sq(f('b')):1,sq(f('e')):1}; c={E(P_('x'),P_('b')):1}
    v=solve(V,R,add((120,d),(8,u),(-32,c)),1); print('note 33: maximum of 120d+8u-32c =',v,' must be >= 135 for the eight other events, so it is excluded')
if 'three' in which:
    ev={0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'}; six=[(i,j) for i in range(3) for j in range(3,6) if j!=i+3]; V=['psi']+[g(i) for i in range(7) for g in (f,P_,T)]
    conf=[add((1,{sq(f(i)):1}),*[(-1,{E(f(i),f(j)):1}) for j in (3,4,5)]) for i in range(3)]; I=(0,1,2,6); Rr=comb((1,psi),*[(-1,f(i)) for i in I]); PR=comb((1,psi),*[(-1,P_(i)) for i in I]); TR=comb((1,psi),*[(-1,T(i)) for i in I])
    for ed,free in (([(6,3)],[]),([(6,3),(6,4)],[(6,5)])): print('note 35, contacts',ed,': minimum of 8[PR,TR]-5|R|^2 =',solve(V,relations(ev,six+ed,free)+conf,add((8,ip(PR,TR)),(-5,ip(Rr,Rr))),-1),' must be <= 0 for the six other events')
