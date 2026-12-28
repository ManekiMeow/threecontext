"""Second pass of check_types.py for the types without a graph in the first pass: another construction, and probabilities that need not be close to 1/10.
Every event first gets a neighbour in each other context; the p solve the balance equations of the components of the three pair graphs (sum of p over the two sides of a component).
usage: check_types2.py FIRST.pkl OUT.pkl SECONDS SEED"""
import sys; ARG=sys.argv[1:]; sys.argv=[sys.argv[0],'none']
from check_types import *; from scipy.optimize import linprog
def gram2(a,rng):
    rows,rhs=[],[]
    for c in CT: r=np.zeros(30); r[c]=1; rows.append(r); rhs.append(1)
    for A in range(3):
        for B in range(A):
            left=set(CT[A]+CT[B])
            while left:
                s={left.pop()}; w=list(s)
                while w:
                    u=w.pop()
                    for y in CT[A]+CT[B]:
                        if a[u,y] and y not in s: s.add(y); w.append(y)
                left-=s; r=np.zeros(30); r[[u for u in s if u//10==A]]=1; r[[u for u in s if u//10==B]]=-1; rows.append(r); rhs.append(0)
    Q=np.array(rows); b=np.array(rhs,float); p=None
    for _ in range(3):                                                           # a random interior point: average of vertices for random objectives, p >= 1/200
        sol=[linprog(rng.normal(size=30),A_eq=Q,b_eq=b,bounds=(.005,1),method='highs') for _ in range(6)]
        if any(s.status for s in sol): return None
        p=np.mean([s.x for s in sol],0); break
    F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(CT[A],CT[B])]); n=len(I); Z=np.zeros((20,n)); Z[I,range(n)]=1; Z[10+J,range(n)]=1; c=np.concatenate([p[CT[A]],p[CT[B]]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n); x=x+np.linalg.lstsq(Z,c-Z@x,rcond=None)[0]
            if abs(Z@x-c).max()>1e-12: return None
            for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return F
def build2(R,rng,tries=400):
    c,e,n=R
    for q in range(tries):
        i=0; j=1 if c==(0,0) else 10; a=np.zeros((30,30),bool); free=[[y for y in CT[k] if y not in (i,j)] for k in range(3)]
        for f in free: rng.shuffle(f)
        def edge(x,y): a[x,y]=a[y,x]=True
        if e: edge(i,j)
        for k in range(3):
            for m in (1,2,3):
                for _ in range(n[k][m-1]):
                    y=free[k].pop()
                    if m&1: edge(i,y)
                    if m&2: edge(j,y)
        can=lambda u,y:not a[u,y] and y not in (i,j) and u not in (i,j) and not (a[u]&a[y]).any(); need=[(u,k) for u in range(30) for k in range(3) if k!=u//10 and not a[u,CT[k]].any()]; fail=False
        while need:
            o=[([y for y in CT[k] if can(u,y)],rng.random(),u,k) for u,k in need]; o.sort(key=lambda z:(len(z[0]),z[1])); L,_,u,k=o[0]
            if not L: fail=True; break
            edge(u,rng.choice(L)); need=[(u,k) for u,k in need if not a[u,CT[k]].any()]
        if fail: continue
        E_=[(x,y) for x in range(30) for y in range(x+1,30) if x//10!=y//10]; rng.shuffle(E_)
        for x,y in E_[:rng.choice((0,30,80,150,300))]:
            if can(x,y): edge(x,y)
        F=gram2(a,np.random.default_rng(rng.randrange(1<<30)))
        if F is not None: return a,F
    return None
if __name__=='__main__':
    first,out,T,seed=ARG[0],ARG[1],float(ARG[2]),int(ARG[3]); index(); rng=random.Random(seed); old=pickle.load(open(first,'rb'))[0]; names=sorted(M.reps); cov,bad,ng=set(),[],0; todo=[t for t in names if t not in old]; print('to do',len(todo),'%.0fs'%(time.time()-T0),flush=True)
    for t in todo:
        if t in cov or time.time()-T0>T: continue
        g=build2(t,rng)
        if g is None: bad.append(t); print('no graph',t,flush=True); continue
        try: new=one_graph(g[0],g[1],set(names)-old-cov)
        except AssertionError as ex: print('assertion',t,ex,flush=True); bad.append(t); continue
        assert t in new; cov|=new; ng+=1; pickle.dump((cov,bad,STAT,ng),open(out,'wb'))
    print('graphs',ng,'covered',len(cov),'without a graph',len(bad),bad[:5],'failures',{l[1]:len(s['fail']) for l,s in STAT.items() if s['fail']},'left',len(set(names)-old-cov),'%.0fs'%(time.time()-T0))
