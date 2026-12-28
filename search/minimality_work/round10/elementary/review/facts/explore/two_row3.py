"""Exploration: two events x,y (x sees e only, y sees b,e), with a further row r of C; how much room is there?  mu>0: feasible by mu, mu<0: infeasible."""
import sys; sys.path.insert(0,'..')
from matrices import Pattern,comb,lin
import cvxpy as cp, numpy as np
def kap(m,a): return min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def run(contact,free=(),vecs=None,ineqs=('note',),row=True,closed=False,dual=False):
    f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i)
    p=Pattern({'x':'C','y':'C','r':'C','b':'B','e':'B'},[('x','e'),('y','b'),('y','e')]+[('r',j) for j in contact],[('r',j) for j in free],('x','y')); var={}
    def val(l): 
        s=0.
        for k,c in l.items(): s=s+(c if k=='one' else c*var.setdefault(k,cp.Variable()))
        return s
    V=[comb((1,v)) for v in (['psi',f('x'),f('y')]+([f('r')] if row else [])+[g(j) for j in 'be' for g in (f,P,T)])] if vecs is None else vecs
    G=cp.bmat([[cp.reshape(val(p.ip(u,v))+0*cp.Constant(0.),(1,1),order='C') for v in V] for u in V])
    d=val(lin((1,p.t('x')),(1,p.t('y')))); u=val(lin((1,p.t('b')),(1,p.t('e')))); c=val(p.entry(P('x'),P('b'))); tr=val(p.t('r')); mu=cp.Variable(); con=[G>>0,mu<=30]
    for q in ineqs:
        if q=='note': con.append((120*d+8*u-32*c-135)/16>=mu)
        elif q=='row': con.append(d+tr-2>=.2*mu)
        elif q=='d': con.append(d-1>=.2*mu)
        elif q=='t': con+= [1-val(p.t(i))>=.2*mu for i in ('x','y','b','e')]
        else: a=float(q); con.append(9*a*a+(2*a-1-kap(8,a))*(9-u)+(8-6*a)*(9-d)-4*(9-d-u+c)>=mu)
    if closed: con+=[d==u]
    pr=cp.Problem(cp.Maximize(mu),con); pr.solve(solver=cp.CLARABEL); return None if pr.value is None else round(float(pr.value),4)
if __name__=='__main__':
    print('no further row: note',run((),row=False),'| note+K8(1.8,2,2.2)',run((),row=False,ineqs=('note','1.8','2.0','2.2')),'| only K8(2)',run((),row=False,ineqs=('2.0',)),'| all+t<=1',run((),row=False,ineqs=('note','1.8','2.0','2.2','t','d')),flush=True)
    for ct,fr in ((('b',),('e',)),(('e',),('b',)),(('b','e'),())):
        print('further row sees',ct,'free',fr,'note+row',run(ct,fr,ineqs=('note','row')),'| K8(1.6..2.2)+row',[run(ct,fr,ineqs=(a,'row')) for a in ('1.6','1.8','2.0','2.2')],'| both',run(ct,fr,ineqs=('note','row','1.6','1.8','2.0','2.2')),flush=True)
