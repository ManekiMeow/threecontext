"""Exploration only: greedy removal of vectors; all linear inequalities are relaxed by one common number mu (weights W); mu_max<0 = contradiction."""
from greedy import *
W=dict(K=1.,six=1.,A7=1.,B7=1.,cap=.1,cap2=.1,one=.1,tri=.2)
def forms(p,A0,which):
    X,Y,PX,PY,TX,TY=[s(L,t) for t in (f,P,T) for L in ((0,1,2),(3,4,5))]; e,v,c=p.val(ip(X,X)),p.val(ip(Y,Y)),p.val(ip(PX,PY)); t=lambda i:p.val({sq(f(i)):1}); F=[]
    for a in A0: F.append(('K',9*a*a+(2*a-1-kap(7,a))*(9-v)+(7-6*a)*(9-e)-4*(9-e-v+c)))
    if 'six' in which: F.append(('six',p.slack()))
    if 'A7' in which: R,PR,TR=m(psi,X),m(psi,PX),m(psi,TX); F.append(('A7',p.val(add((6,ip(R,R)),(-8,ip(PR,TR))))))
    if 'B7' in which: R,PR,TR=m(psi,Y),m(psi,PY),m(psi,TY); F.append(('B7',p.val(add((6,ip(R,R)),(-8,ip(PR,TR))))))
    if 'cap' in which: F+=[('cap',1-t(i)) for i in (3,4,5,6)]
    if 'cap2' in which: F+=[('cap2',14/15-t(i)) for i in (0,1,2)]
    if 'one' in which: F+=[('one',e+t(6)-3),('one',e-2)]
    if 'tri' in which: F+=[('tri',2*e+v-95/14)]
    return F
def measure3(case,B,which,A0,dual=False):
    p=Prob(case); mu=cp.Variable(); F=forms(p,A0,which); con=[p.G(b)>>0 for b in B if b]+[g>=W[n]*mu for n,g in F]+[mu<=20]; q=cp.Problem(cp.Maximize(mu),con)
    for sol in (cp.CLARABEL,):
        try: q.solve(solver=sol)
        except Exception: continue
        if q.value is not None: return (float(q.value),[(n,float(c.dual_value)) for (n,g),c in zip(F,con[sum(1 for b in B if b):])]) if dual else float(q.value)
    return 99.
if __name__=='__main__':
    case=int(sys.argv[1]); which=[w for w in sys.argv[2].split(',') if w!='-']; A0=[float(a) for a in sys.argv[3].split(',')]; limit=float(sys.argv[4]); stop=float(sys.argv[5]) if len(sys.argv)>5 else -.004
    t0=time.time(); B=list(map(list,blocks(case))); print('case',case,which,A0,'start',measure3(case,B,which,A0,True),flush=True)
    while time.time()-t0<limit:
        R=[]
        for k in (0,1):
            for i in range(len(B[k])):
                if k==0 and i==0: continue
                B2=[b[:] for b in B]; del B2[k][i]; R.append((measure3(case,B2,which,A0),k,i))
        if not R: break
        r,k,i=min(R)
        if r>stop: print('no further removal, best',r); break
        print('%5.1fs %d+%d  mu=%.4f  removed %s'%(time.time()-t0,len(B[0])-(k==0),len(B[1])-(k==1),r,show([B[k][i]])),flush=True); del B[k][i]
    print('left:',show(B[0]),'|',show(B[1]),'duals',measure3(case,B,which,A0,True),flush=True)
