"""Exploration only (numerical): the six-cycle with a fourth row, extra valid inequalities added; which vectors are needed?"""
import sys; sys.path[:0]=['..']
import numpy as np, cvxpy as cp, warnings, time; warnings.filterwarnings('ignore')
from gramspace import *; from exact import *
sq=lambda v:E(v,v); f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i); psi={'psi':1}
ev={0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'}; six=[(i,j) for i in range(3) for j in range(3,6) if j!=i+3]
conf=[add((1,{sq(f(i)):1}),*[(-1,{E(f(i),f(j)):1}) for j in (3,4,5)]) for i in range(3)]
s=lambda L,t:comb(*[(1,t(i)) for i in L]); m=lambda a,b:comb((1,a),(-1,b))
kap=lambda m,a:min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
class Prob:
    def __init__(p,case,V=None):
        ed,free=(([(6,3)],[]),([(6,3),(6,4)],[(6,5)]))[case]; p.S=Space(relations(ev,six+ed,free)+conf); p.V=V or ['psi']+[g(i) for i in range(7) for g in (f,P,T)]; p.x={}
    def val(p,form):
        out=0.0
        for k,c in p.S.reduce(form).items():
            if k==E('psi','psi'): out=out+9.0*float(c); continue
            if k not in p.x: p.x[k]=cp.Variable()
            out=out+float(c)*p.x[k]
        return out
    def G(p,vecs): return cp.bmat([[p.val(ip(a,b)) for b in vecs] for a in vecs])
    def cons(p,which):
        X,Y,PX,PY,TX,TY=[s(L,t) for t in (f,P,T) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY)); t=lambda i:p.val({sq(f(i)):1}); C=[]
        if 'tri' in which: C+=[2*e+v>=95/14]
        if 'cap' in which: C+=[t(i)<=1 for i in (3,4,5,6)]+[t(i)<=14/15 for i in (0,1,2)]
        if 'one' in which: C+=[e+t(6)>=3,e>=2]
        if 'A7' in which: R,PR,TR=m(psi,X),m(psi,PX),m(psi,TX); C+=[p.val(add((6,ip(R,R)),(-8,ip(PR,TR))))>=0]
        if 'B7' in which: R,PR,TR=m(psi,Y),m(psi,PY),m(psi,TY); C+=[p.val(add((6,ip(R,R)),(-8,ip(PR,TR))))>=0]
        if 'K7' in which:
            for a in np.linspace(1.2,1.8,7): C+=[9*a*a+(2*a-1-kap(7,a))*(9-v)+(7-6*a)*(9-e)-4*(9-e-v+c)>=0]
        return C
    def slack(p): I=(0,1,2,6); R,PR,TR=[m(psi,s(I,t)) for t in (f,P,T)]; return p.val(add((5,ip(R,R)),(-8,ip(PR,TR))))
def solve(case,vecs,which):
    p=Prob(case); con=[p.G(vecs)>>0]+p.cons(which); q=cp.Problem(cp.Maximize(p.slack()),con)
    try: q.solve(solver=cp.CLARABEL)
    except Exception as ex: return None,'err'
    return q.value,q.status
ALL=('tri','cap','one','A7','B7','K7')
if __name__=='__main__':
    V=[{'psi':1}]+[{g(i):1} for i in range(7) for g in (f,P,T)]
    for case in (0,1):
        print('case',case,'no extra',solve(case,V,()),'all extra',solve(case,V,ALL),flush=True)
        for w in ALL: print('   only',w,solve(case,V,(w,))[0],' all but',w,solve(case,V,[u for u in ALL if u!=w])[0],flush=True)
