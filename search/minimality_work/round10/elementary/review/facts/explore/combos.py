"""Exploration only: which combinations of f_j, P f_j, T f_j of the columns are enough, with K7(a0) and e+t_6>=3 only?"""
from greedy3 import *
def meas(case,B,a0,rel=(1.,.2),dual=False,extra=()):
    p=Prob(case); mu=cp.Variable(); X,Y,PX,PY=[s(L,t) for t in (f,P) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY)); t=lambda i:p.val({sq(f(i)):1})
    F=[9*a0*a0+(2*a0-1-kap(7,a0))*(9-v)+(7-6*a0)*(9-e)-4*(9-e-v+c)-rel[0]*mu,e+t(6)-3-rel[1]*mu]
    if 'v3' in extra: F+=[3-v-.2*mu]
    if 't6' in extra: F+=[1-t(6)-.2*mu]
    G_=[p.G(b)>>0 for b in B if b]; con=G_+[g>=0 for g in F]+[mu<=20]; q=cp.Problem(cp.Maximize(mu),con); q.solve(solver=cp.CLARABEL)
    r=None if q.value is None else round(float(q.value),4)
    return (r,[c.dual_value for c in con],[float(z.value) if hasattr(z,'value') else z for z in (e,v,c,t(6))]) if dual else r
def col(j,kinds):
    D=dict(f={f(j):1},P={P(j):1},T={T(j):1},V={P(j):2,T(j):2,f(j):-1},S={P(j):1,T(j):1},D={P(j):1,T(j):-1})
    return [D[k] for k in kinds]
if __name__=='__main__':
    rows=[{'psi':1}]+[{f(i):1} for i in (0,1,2,6)]
    for case in (0,1):
        for a0 in (1.6,1.65,5/3,1.7):
            print('case',case,'a0 %.3f'%a0,{k:meas(case,[rows+[w for j in (3,4,5) for w in col(j,k)]],a0) for k in ('fPT','V','VP','VT','Vf','PT','fP','fT','S')},flush=True)
