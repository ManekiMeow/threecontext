"""the four types with N_Y(i)+N_Y(j)=Y, N_Z(i)+N_Z(j)=Z (the graph between Y and Z has two components): formal configurations with equal sums of p on the two sides of each component"""
import sys,time; from compare import *; import expected as EX
C=Compare(); seen=pickle.load(open('forced.pkl','rb'))[1]; rng=np.random.default_rng(3); rnd=random.Random(3); idx={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; worst=0; tested=0
for k in (2,3,4,5):
    d,e=(k,10-k),(10-k,k); t=((0,0),(),((0,0,0),(k,10-k,0),(10-k,k,0))); rep=EX.FULL[t][0]
    while True:
        N=[0]*30; join=lambda a,b:(N.__setitem__(a,N[a]|1<<b),N.__setitem__(b,N[b]|1<<a)); Y1,Y2=list(range(10,10+k)),list(range(10+k,20)); Z1,Z2=list(range(20,30-k)),list(range(30-k,30))      # i=0: Y1,Z1; j=1: Y2,Z2
        for y in Y1+Z1: join(0,y)
        for y in Y2+Z2: join(1,y)
        o=[(a,b) for a in range(2,30) for b in range(a+1,30) if a//10!=b//10]; rnd.shuffle(o)
        for a,b in o:
            if not N[a]&N[b]: join(a,b)
        a=np.array([[bool(N[x]>>y&1) for y in range(30)] for x in range(30)])
        try:
            p=1+.02*rng.normal(size=30); p[:10]/=p[:10].sum(); s=k/10+.003
            for S,v in ((Y1,s),(Z2,s),(Y2,1-s),(Z1,1-s)): p[S]*=v/p[S].sum()
            F=np.diag(p).astype(complex)
            for A in range(3):
                for B in range(A):
                    I,J=np.nonzero(a[10*A:10*A+10,10*B:10*B+10]); n=len(I); Q_=np.zeros((20,n)); Q_[I,range(n)]=1; Q_[10+J,range(n)]=1; b=np.concatenate([p[10*A:10*A+10],p[10*B:10*B+10]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n); x=x+np.linalg.lstsq(Q_,b-Q_@x,rcond=None)[0]; assert abs(Q_@x-b).max()<1e-11
                    for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
            break
        except AssertionError: continue
    cfg=evalmodel.Config([list(range(10*c,10*c+10)) for c in range(3)],a,F); vals,freq,miss=evalmodel.evaluate(cfg,idx,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; val=C.A@x; sc=C.B@abs(x); D=Dm.Dir(cfg).compute()
    for num,(key,r,ks) in enumerate(C.items):
        n=Dm.KEY[key]
        if n not in('c46','c47','c49','c62'): continue
        q0=(ks[0] if n in('c46','c47') else ks[0][0])[1]; dd,ee,(aa,bb)=q0
        if EX.FULL.get(((0,0),(),((0,0,0),(dd[0]-aa,ee[0]-aa,aa),(dd[1]-bb,ee[1]-bb,bb))),(0,))[0]!=rep: continue
        o,m=C.slot[num]; v=val[o:o+m*m].reshape(m,m); q=sc[o:o+m*m].max(); assert q>1e-9
        for kk in ks: w=D[n].get(kk[0],0) if n=='c62' else D[n].get(kk,0); w=w[np.ix_(kk[1],kk[1])] if n=='c62' else w; err=abs(v-w).max()/q; worst=max(worst,err); assert err<1e-9
        seen[num]=True; tested+=1
print('rows tested',tested,'largest relative deviation %.1e'%worst); pickle.dump((None,seen),open('forced.pkl','wb'))
