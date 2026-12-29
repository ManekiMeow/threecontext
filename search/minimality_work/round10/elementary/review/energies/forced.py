"""The rows of single pair types that the 296 graphs of cov.npz do not reach, tested on triangle-free graphs built around the missing type (not maximal, other pair types may lie outside the model; the rows of one type only use its own variables).
usage: forced.py SECONDS RESULT.pkl ..."""
import sys,time; from compare import *; import expected as EX; START=time.time()
C=Compare(); seen=np.zeros(len(C.items),bool)
for f in sys.argv[2:]: seen|=pickle.load(open(f,'rb'))[1]
single={'c46','c47','c49','c62','d43','d48','d51','d52','p18','p26'}; rnd=random.Random(5); todo={}
for num,(key,r,ks) in enumerate(C.items):
    n=Dm.KEY[key]
    if seen[num] or n not in single: continue
    if n[0]=='c': d,e,(a,b)=(ks[0] if n in('c46','c47') else ks[0][0])[1]; t=((0,0),(),((0,0,0),(d[0]-a,e[0]-a,a),(d[1]-b,e[1]-b,b)))
    else: d,h=ks[0][:2]; t=EX.EC[d,h]
    todo.setdefault(EX.FULL[t][0],[]).append(num)
print('types to reach',len(todo),'rows',sum(map(len,todo.values())),flush=True)
def build(t,tries=4000):
    c,edge,n=t; pairs=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]
    for _ in range(tries):
        i=0; j=1 if c[1]==0 else 10; N=[0]*30; bad=False
        def join(a,b): N[a]|=1<<b; N[b]|=1<<a
        if edge: join(i,j)
        for x in range(3):
            pool=[y for y in range(10*x,10*x+10) if y not in(i,j)]; rnd.shuffle(pool); k=0
            for who,m in enumerate(n[x]):
                for y in pool[k:k+m]:
                    if who!=1: join(i,y)
                    if who!=0: join(j,y)
                k+=m
        o=[(a,b) for a,b in pairs if not {a,b}&{i,j}]; rnd.shuffle(o)
        for a,b in o:
            if not N[a]&N[b]: N[a]|=1<<b; N[b]|=1<<a
        a=np.array([[bool(N[x]>>y&1) for y in range(30)] for x in range(30)]); ok=True
        for A in range(3):
            for B in range(A):
                s={10*A}; w=[10*A]
                while w:
                    v=w.pop()
                    for y in np.flatnonzero(a[v]):
                        if y//10 in(A,B) and y not in s: s.add(y); w.append(y)
                ok&=len(s)==20
        if ok: return a
    return None
idx={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; worst=0; done=0; fail=[]; tested=0
for t,nums in todo.items():
    if time.time()-START>float(sys.argv[1]): print('time'); break
    a=build(t)
    if a is None: fail.append(t); continue
    cfg=config(1,a=a); vals,freq,miss=evalmodel.evaluate(cfg,idx,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; val=C.A@x; sc=C.B@abs(x); D=Dm.Dir(cfg).compute(); done+=1
    for num in nums:
        key,r,ks=C.items[num]; o,m=C.slot[num]; v=val[o:o+m*m].reshape(m,m); q=sc[o:o+m*m].max(); n=Dm.KEY[key]; d=D[n]; assert q>1e-9,(t,key)
        for k in ks: w=d.get(k[0],0) if n=='c62' else d.get(k,0); w=w[np.ix_(k[1],k[1])] if n=='c62' else w; e=abs(v-w).max()/q; worst=max(worst,e); assert e<1e-9,(t,key,v,w)
        tested+=1; seen[num]=True
print('types reached',done,'rows tested',tested,'largest relative deviation %.1e'%worst,'no graph found for',len(fail),[ (EX.degrees(t),t[2]) for t in fail][:60],'%.0fs'%(time.time()-START)); pickle.dump((None,seen),open('forced.pkl','wb'))
