"""Exploration: two events with the exact average inequality -9+9d-8([Px,Ty]+[Py,Tx]) >= 0 (sum of the 8 other V_i) and P,T of all four events."""
import sys; sys.path.insert(0,'..')
from matrices import Pattern,comb,lin
import cvxpy as cp, numpy as np
np.set_printoptions(precision=3,suppress=True,linewidth=200)
kap=lambda m,a:min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i)
def run(vecs,use=('avg',),dual=False,rel=dict(avg=1.,note=1.,K=1.,avgB=1.),a0=2.):
    p=Pattern({'x':'C','y':'C','b':'B','e':'B'},[('x','e'),('y','b'),('y','e')],(),('x','y')); var={}
    def val(l):
        s=0.
        for k,c in l.items(): s=s+(c if k=='one' else c*var.setdefault(k,cp.Variable()))
        return s
    blocks=[cp.bmat([[cp.reshape(val(p.ip(u,v))+0*cp.Constant(0.),(1,1),order='C') for v in V] for u in V]) for V in vecs]
    d=val(lin((1,p.t('x')),(1,p.t('y')))); u=val(lin((1,p.t('b')),(1,p.t('e')))); c=val(p.entry(P('x'),P('b'))); mu=cp.Variable(); con=[G>>0 for G in blocks]+[mu<=30]
    if 'avg' in use: con.append(-9+9*d-8*val(lin((1,p.entry(P('x'),T('y'))),(1,p.entry(P('y'),T('x')))))>=rel['avg']*mu)
    if 'avgB' in use: con.append(-9+9*u-8*val(lin((1,p.entry(P('b'),T('e'))),(1,p.entry(P('e'),T('b')))))>=rel['avgB']*mu)
    if 'note' in use: con.append((120*d+8*u-32*c-135)/16>=rel['note']*mu)
    if 'K' in use: con.append(9*a0*a0+(2*a0-1-kap(8,a0))*(9-u)+(8-6*a0)*(9-d)-4*(9-d-u+c)>=rel['K']*mu)
    pr=cp.Problem(cp.Maximize(mu),con); pr.solve(solver=cp.CLARABEL); r=None if pr.value is None else round(float(pr.value),4)
    return (r,con,{k:round(float(v.value),4) for k,v in var.items()}) if dual else r
e_=lambda v:comb((1,v))
all13=[e_('psi')]+[e_(g(i)) for i in 'xybe' for g in (f,P,T)]
if __name__=='__main__':
    print('13 vectors: avg',run([all13]),'avgB',run([all13],('avgB',)),'avg+avgB',run([all13],('avg','avgB')),'avg+K',run([all13],('avg','K')),'avgB+K',run([all13],('avgB','K')),'all',run([all13],('avg','avgB','K')),flush=True)
    r,con,v=run([all13],('avg','avgB','K'),dual=True); print(v); M=con[0].dual_value; print('eigenvalues',np.linalg.eigvalsh(M)); print('duals',[float(c.dual_value) for c in con[2:]])
