"""Exploration only: greedy removal of vectors; measure = largest possible slack of the six-row inequality 5|R|^2-8[PR,TR] >= 0, given the integrality inequality K7(a0) and further linear inequalities (negative = contradiction)."""
from greedy import *
def measure2(case,B,which,A0):
    p=Prob(case); con=[p.G(b)>>0 for b in B if b]+p.cons(which)
    X,Y,PX,PY=[s(L,t) for t in (f,P) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY))
    con+=[9*a0*a0+(2*a0-1-kap(7,a0))*(9-v)+(7-6*a0)*(9-e)-4*(9-e-v+c)>=0 for a0 in A0]; o=p.slack(); q=cp.Problem(cp.Maximize(o),con+[o<=50])
    try: q.solve(solver=cp.CLARABEL)
    except Exception: return 99.
    if q.status.startswith('infeasible'): return -99.
    return 99. if q.value is None else float(q.value)
if __name__=='__main__':
    case=int(sys.argv[1]); which=[w for w in sys.argv[2].split(',') if w!='-']; A0=[float(a) for a in sys.argv[3].split(',')]; limit=float(sys.argv[4])
    t0=time.time(); B=list(map(list,blocks(case))); print('case',case,which,A0,'start',measure2(case,B,which,A0),flush=True)
    while time.time()-t0<limit:
        R=[]
        for k in (0,1):
            for i in range(len(B[k])):
                if k==0 and i==0: continue
                B2=[b[:] for b in B]; del B2[k][i]; R.append((measure2(case,B2,which,A0),k,i))
        if not R: break
        r,k,i=min(R)
        if r>-.004: print('no further removal, best',r); break
        print('%5.1fs %d+%d  slack=%.4f  removed %s'%(time.time()-t0,len(B[0])-(k==0),len(B[1])-(k==1),r,show([B[k][i]])),flush=True); del B[k][i]
    print('left:',show(B[0]),'|',show(B[1]),flush=True)
