"""Exploration: one case only - row 6 sees column 3, nothing is assumed about columns 4 and 5.  Vectors psi, rows f_i, reflected columns A_j=(2P-1)f_j and T_j=Pi_C f_j."""
from greedy3 import *
import seven
class ProbS(Prob):
    def __init__(p,ed=((6,3),),free=((6,4),(6,5))): p.S=Space(relations(ev,six+list(ed),list(free))+conf); p.x={}
A_=lambda j:{P(j):2,f(j):-1}; Tj=lambda j:{T(j):1}
def meas(vecs,a0,ed=((6,3),),free=((6,4),(6,5)),rel=(1.,.2),dual=False,six_=False):
    p=ProbS(ed,free); mu=cp.Variable(); X,Y,PX,PY=[s(L,t) for t in (f,P) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY)); t=lambda i:p.val({sq(f(i)):1})
    F=[9*a0*a0+(2*a0-1-kap(7,a0))*(9-v)+(7-6*a0)*(9-e)-4*(9-e-v+c)-rel[0]*mu,e+t(6)-3-rel[1]*mu]
    if six_: F.append(p.slack()-mu)
    G_=[p.G(b)>>0 for b in vecs if b]; con=G_+[g>=0 for g in F]+[mu<=20]; q=cp.Problem(cp.Maximize(mu),con); q.solve(solver=cp.CLARABEL)
    r=None if q.value is None else round(float(q.value),4)
    return (r,[c.dual_value for c in con],[float(getattr(z,'value',z)) for z in (e,v,c,t(6))]) if dual else r
rows=[{'psi':1}]+[{f(i):1} for i in (0,1,2,6)]
if __name__=="__main__":
    full=rows+[w for j in (3,4,5) for w in ({f(j):1},{P(j):1},{T(j):1})]; AT=rows+[w for j in (3,4,5) for w in (A_(j),Tj(j))]; allv=full+[{g(i):1} for i in (0,1,2,6) for g in (P,T)]
    for a0 in (1.55,1.6,1.625,1.65,5/3):
        print('a0 %.3f'%a0,'one contact, rest free:  f,P,T',meas([full],a0),' A,T',meas([AT],a0),'| all vectors',meas([allv],a0),'| with six-row inequality',meas([allv],a0,six_=True),flush=True)
