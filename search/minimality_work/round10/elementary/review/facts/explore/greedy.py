"""Exploration only: greedy removal of vectors, symmetrized blocks, extra inequalities.  measure: largest possible slack mu of the integrality inequality K7(a0) (negative = contradiction)."""
from seven import *
import sys
def blocks(case):
    a,b=((1,2),(0,1))[case]; o=(0,2)[case]           # the two exchanged pairs a,b (rows) with columns a+3,b+3 ; the fixed pair o
    S1=[{'psi':1}]+[{g(i):1} for i in (o,o+3,6) for g in (f,P,T)]+[{g(i):1,g(j):1} for i,j in ((a,b),(a+3,b+3)) for g in (f,P,T)]
    S2=[{g(i):1,g(j):-1} for i,j in ((a,b),(a+3,b+3)) for g in (f,P,T)]
    return S1,S2
def measure(case,B,which,a0,six=True):
    p=Prob(case); con=[p.G(b)>>0 for b in B if b]+p.cons(which)
    if six: con.append(p.slack()>=0)
    X,Y,PX,PY=[s(L,t) for t in (f,P) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY)); K=9*a0*a0+(2*a0-1-kap(7,a0))*(9-v)+(7-6*a0)*(9-e)-4*(9-e-v+c)
    mu=cp.Variable(); q=cp.Problem(cp.Maximize(mu),con+[K>=mu,mu<=10])
    try: q.solve(solver=cp.CLARABEL)
    except Exception: return None
    return None if q.value is None else float(q.value)
def show(b): return ' '.join('+'.join(('' if c>0 else '-')+(k if k=='psi' else {'f':'f','P':'P','T':'T'}[k[0]]+str(k[1])) for k,c in v.items()) for v in b)
if __name__=='__main__':
    case=int(sys.argv[1]); which=sys.argv[2].split(',') if len(sys.argv)>2 and sys.argv[2] else []; a0=float(sys.argv[3]) if len(sys.argv)>3 else 1.5; six_=not(len(sys.argv)>4 and sys.argv[4]=='no'); limit=float(sys.argv[5]) if len(sys.argv)>5 else 90
    t0=time.time(); B=list(map(list,blocks(case))); cur=measure(case,B,which,a0,six_); print('case',case,which,a0,'six-row inequality',six_,'start',cur,flush=True)
    while time.time()-t0<limit:
        best=None
        for k in (0,1):
            for i in range(len(B[k])):
                if k==0 and i==0: continue
                B2=[b[:] for b in B]; del B2[k][i]; r=measure(case,B2,which,a0,six_)
                if r is not None and (best is None or r<best[0]): best=(r,k,i)
            if time.time()-t0>limit: break
        if best is None or best[0]>-.002: print('no further removal',best); break
        r,k,i=best; print('%5.1fs %d+%d  mu=%.4f  removed %s'%(time.time()-t0,len(B[0])-(k==0),len(B[1])-(k==1),r,show([B[k][i]])),flush=True); del B[k][i]
    print('left:',show(B[0]),'|',show(B[1]))
