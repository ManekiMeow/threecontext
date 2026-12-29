"""Column generation: is there a graph, or a mixture of graphs, that passes every inequality of the averaged model?"""
import sys,random; from solve2 import *
FULL=(1<<10)-1
class Gr:
    """bitmask graph: n[v][x] = neighbours of v in context x"""
    def __init__(s,E): s.n=[[sum(1<<(w%10) for w in E[v] if w//10==x) for x in range(3)] for v in range(30)]
    def copy(s): g=Gr.__new__(Gr); g.n=[r[:] for r in s.n]; return g
    def edge(s,a,b): return s.n[a][b//10]>>(b%10)&1
    def flip(s,a,b): s.n[a][b//10]^=1<<(b%10); s.n[b][a//10]^=1<<(a%10)
    def can(s,a,b): t=3-a//10-b//10; return not s.edge(a,b) and not s.n[a][t]&s.n[b][t]
    def complete(s,rnd):
        while True:
            c=[(max(s.deg(a),s.deg(b))+rnd.random()*2,a,b) for a in range(30) for b in range(10*(a//10)+10,30) if s.can(a,b)]
            if not c: return s
            _,a,b=min(c); s.flip(a,b)
    def deg(s,v): return sum(x.bit_count() for x in s.n[v])
    def key(s): return tuple(map(tuple,s.n))
    def freq(s):
        f=defaultdict(int); n=s.n; bc=int.bit_count
        for A,B,C in itertools.permutations(range(3)):
            for i in range(10*A,10*A+10):
                x,y=n[i][B],n[i][C]
                for j in range(10*A,10*A+10):
                    if i!=j:
                        u,v=n[j][B],n[j][C]; f[(0,0),(),((0,0,0),(bc(x&~u),bc(u&~x),bc(x&u)),(bc(y&~v),bc(v&~y),bc(y&v)))]+=10
                for j in range(10*B,10*B+10):
                    e=x>>(j-10*B)&1; u,v=n[j][A],n[j][C]
                    f[(0,1),((0,1),) if e else (),((0,bc(u)-e,0),(bc(x)-e,0,0),(bc(y&~v),bc(v&~y),bc(y&v)))]+=9
        return {k:x/5400 for k,x in f.items()}
    def low(s): return sum(min(s.n[v][x].bit_count() for x in range(3) if x!=v//10)<=2 for v in range(30))
def classes(P,g):
    """class variable -> value; None if a profile is forbidden"""
    o={}
    for k,x in g.freq().items():
        r=P.get(k,({},))[0]
        if not r: return None
        (i,c),=r.items(); o[i]=x/c
    return o
BASE=10**7
def master(d,cols,iters=100,verbose=False):
    U=set().union(*cols); inv={i:k for k,i in d['ids'].items()}; prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
    present={inv[i][0] for i in U if prof(inv[i])}; zero={i for k,i in d['ids'].items() if prof(k) and k[0] not in present}
    def sub(row): return {i:c for i,c in row.items() if c and i not in zero}
    eq=[sub(r) for r in d['eq']]; ch=True
    while ch:
        ch=False; new=[]
        for r in eq:
            u=[i for i in r if i]
            if len(u)==1 and not r.get(0): zero.add(u[0]); ch=True
            elif u: new.append(r)
        if ch: eq=[sub(r) for r in new]
    pos=[]; blocks=[]; seen=set()
    for r in d['pos']:
        r=sub(r)
        if any(r): pos.append(r)
    for b in d['blocks']:
        B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
        if not keep: continue
        B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
        if key not in seen: seen.add(key); (pos.append(B[0][0]) if len(B)==1 else blocks.append(B))
    U=sorted(i for i in U if i not in zero)
    link=[{i:1.,**{BASE+g:-c[i] for g,c in enumerate(cols) if i in c}} for i in U]; 
    keep=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in eq]); eq=[eq[i] for i in keep]
    # drop model equations implied by the graphs: those only in class variables
    cv=set(U)|{0}; eq=[r for r in eq if not set(r)<=cv]
    E=link+[{**{BASE+g:1. for g in range(len(cols))},0:-1.}]+eq
    r,x,ids=conic2(E,pos,blocks,len(cols),iters,verbose); z=r.z; price={i:z[k] for k,i in enumerate(U)}
    return r,[x[BASE+g] for g in range(len(cols))],price,z[len(U)],(len(ids),len(E),len(pos),len(blocks))
def conic2(eq,pos,blocks,K,iters,verbose):
    ids=sorted({i for r in eq+pos for i in r if i}|{i for B in blocks for row in B for x in row for i in x if i}); ix={i:k for k,i in enumerate(ids)}; n=len(ids)+1; u=n-1
    I,J,V,b=[],[],[],[]; m=0; sc=lambda r:max(1.,max(map(abs,r.values()),default=0))
    def put(j,v): I.append(m);J.append(j);V.append(v)
    for r in eq:
        s=sc(r)
        for i,c in r.items():
            if i: put(ix[i],c/s)
        b.append(-r.get(0,0)/s); m+=1
    m0=m
    for g in range(K): put(ix[BASE+g],-1.); b.append(0.); m+=1
    for r in pos:
        s=sc(r)
        for i,c in r.items():
            if i: put(ix[i],-c/s)
        put(u,-1.); b.append(r.get(0,0)/s); m+=1
    cones=[clarabel.ZeroConeT(m0),clarabel.NonnegativeConeT(m-m0)]
    for B in blocks:
        q=len(B); w=max(sc(x) for row in B for x in row); s=max(1,int((w/32)**.5))**2
        for j in range(q):
            for i in range(j+1):
                h=1. if i==j else sqrt(2)
                for k,c in B[i][j].items():
                    if k: put(ix[k],-h*c/s)
                if i==j: put(u,-1./s)
                b.append(h*B[i][j].get(0,0)/s); m+=1
        cones.append(clarabel.PSDTriangleConeT(q))
    A=sparse.csc_matrix((V,(I,J)),shape=(m,n)); q=np.zeros(n); q[u]=5
    st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_threads=1
    for k,v in dict(direct_solve_method='faer',static_regularization_constant=1e-8,dynamic_regularization_delta=2e-7,iterative_refinement_stop_ratio=1.1,iterative_refinement_max_iter=25,tol_gap_abs=1e-10,tol_feas=1e-10,max_step_fraction=.96,max_iter=iters).items(): setattr(st,k,v)
    r=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),q,A,np.array(b),cones,st).solve(); return r,{i:r.x[k] for i,k in ix.items()},ids
def score(price,zs,c,miss=0.): return sum(x*price.get(i,miss) for i,x in c.items())-zs, sum(1 for i in c if i not in price)
def search(P,price,zs,starts,secs,seed,maxnew=0):
    """annealed local search for graphs with positive score"""
    rnd=random.Random(seed); best={}; t0=time.time(); steps=0
    while time.time()-t0<secs:
        g=rnd.choice(starts).copy(); c=classes(P,g)
        if c is None: continue
        s,new=score(price,zs,c); T=1e-5+3e-4*rnd.random(); stall=0
        while stall<150 and time.time()-t0<secs:
            steps+=1; h=g.copy(); ed=[(a,10*x+b) for a in range(30) for x in range(a//10+1,3) for b in range(10) if h.n[a][x]>>b&1]
            for a,b in rnd.sample(ed,rnd.choice((1,1,2,3))): h.flip(a,b)
            if rnd.random()<.6:   # force a chosen new edge by removing what blocks it
                a=rnd.randrange(30); b=rnd.choice([w for w in range(30) if w//10!=a//10]); t=3-a//10-b//10
                if not h.edge(a,b):
                    for w in range(10):
                        if (h.n[a][t]&h.n[b][t])>>w&1: h.flip(rnd.choice((a,b)),10*t+w)
                    h.flip(a,b)
            h.complete(rnd); c=classes(P,h)
            if c is None or not 1<=h.low()<=15: stall+=1; continue
            s2,n2=score(price,zs,c)
            if n2<=maxnew and (s2>s or rnd.random()<np.exp((s2-s)/T)): 
                stall=0 if s2>s else stall+1; g,s=h,s2; best[h.key()]=(s2,n2,h)
            else: stall+=1
    return sorted(best.values(),key=lambda t:-t[0]),steps
if __name__=='__main__':
    kind,tag,rounds,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); d=pickle.load(open(kind+'.pkl','rb')); P=d['pairs']; rnd=random.Random(seed)
    pool=[]; seen=set()
    for g in json.load(open('good.json')):
        if g[3]<=15:
            h=Gr([set(x) for x in g[5]]); 
            if h.key() not in seen: seen.add(h.key()); pool.append(h)
    ix=list(map(int,sys.argv[5].split(','))) if len(sys.argv)>5 else range(len(pool)); act=[pool[i] for i in ix if i<len(pool)]; print('pool',len(pool),'start',len(act),flush=True)
    for it in range(rounds):
        t=time.time(); cols=[classes(P,g) for g in act]; r,w,price,zs,size=master(d,cols); 
        print(f'round {it} graphs {len(act)} size {size} shift {r.x[-1]:.3e} {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} it {r.iterations} {time.time()-t:.0f}s weights',[(k,round(v,3),act[k].low()) for k,v in enumerate(w) if v>.004],flush=True)
        t=time.time(); found,steps=search(P,price,zs,[g for g,v in zip(act,w) if v>1e-3] or act,60,seed+it,maxnew=int(sys.argv[6]) if len(sys.argv)>6 else 6); 
        print('   search',steps,'steps, best scores',[(round(float(a),6),b,h.low()) for a,b,h in found[:5]],flush=True)
        pickle.dump(([g.key() for g in act],list(map(float,w)),float(r.x[-1])),open(f'cg_{tag}.pkl','wb'))
        keep=[g for g,v in zip(act,w) if v>1e-4 or rnd.random()<.15]; add=[]
        for a,b,h in found:
            if len(add)<12 and all(sum((x^y).bit_count() for r1,r2 in zip(h.n,q.n) for x,y in zip(r1,r2))>12 for q in add): add.append(h)
        act=keep+add
