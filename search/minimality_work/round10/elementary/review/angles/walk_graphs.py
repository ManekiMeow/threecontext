"""Random walk in the maximal triangle-free (10,10,10) graphs whose pair types all belong to the model (own generator, to reach rare shapes).
usage: walk_graphs.py SECONDS SEED OUT.pkl [EARLIER_OUT.pkl ...]
Step: force a random non-edge (deleting edges that would close a triangle) or delete a few edges, complete greedily in random order, keep the graph if all pair types are types of the model."""
import sys,time,pickle; T0=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from target_graphs import orbit,matrix
PC=[bin(x).count('1') for x in range(1024)]; MASK=[1023<<(10*c) for c in range(3)]
PAIRS=[(x,y) for x in range(30) for y in range(x+1,30) if x//10!=y//10]
def complete(N,rng):
    P=PAIRS[:]; rng.shuffle(P)
    if rng.random()<.5:
        w=[rng.random()**rng.choice((1,2,3)) for _ in range(30)]; s=rng.choice((.5,1,2)); P.sort(key=lambda p:rng.random()-s*(w[p[0]]+w[p[1]])*rng.random())
    for x,y in P:
        if not N[x]>>y&1 and not N[x]&N[y]: N[x]|=1<<y; N[y]|=1<<x
def step(N,rng):
    N=N[:]; u=rng.random()
    if u<.6:
        for _ in range(rng.choice((1,1,2,3))):
            while True:
                x,y=rng.choice(PAIRS)
                if not N[x]>>y&1: break
            z=N[x]&N[y]
            for v in range(30):
                if z>>v&1: a=rng.choice((x,y)); N[a]&=~(1<<v); N[v]&=~(1<<a)
            N[x]|=1<<y; N[y]|=1<<x
    else:
        E=[p for p in PAIRS if N[p[0]]>>p[1]&1]
        for x,y in rng.sample(E,rng.randint(1,10)): N[x]&=~(1<<y); N[y]&=~(1<<x)
    complete(N,rng); return N
def sub(N,x,c): return N[x]>>(10*c)&1023
def ktypes(N):
    """pair keys as in evalmodel.py; None if some event has no neighbour in a context, or two leaves lie in one context"""
    for c in range(3):
        lv=0
        for x in range(10*c,10*c+10):
            d=[PC[sub(N,x,b)] for b in range(3) if b!=c]
            if min(d)<1 or sum(d)>10 or max(d)<2: return None
            lv+=min(d)==1
        if lv>1: return None
    out=set()
    for i in range(30):
        A=i//10
        for j in range(30):
            if i==j: continue
            B=j//10
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]):
                n=[]
                for c in o:
                    x=(N[i]&~(1<<j))>>(10*c)&1023; y=(N[j]&~(1<<i))>>(10*c)&1023; n.append((PC[x&~y],PC[y&~x],PC[x&y]))
                out.add(((0,0) if A==B else (0,1),((0,1),) if N[i]>>j&1 else (),tuple(n)))
    return out
def masks(a): return [sum(1<<y for y in range(30) if a[x,y]) for x in range(30)]
if __name__=='__main__':
    lim,seed,out=float(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; rng=random.Random(seed); d=pickle.load(open(ROWS+'names.pkl','rb')); rep={}
    for q in d['reps']:
        for k in orbit(q): rep[k]=q
    allow={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; good={q for q in d['reps'] if d['ids'][q,'r'] in allow}
    met=set(); G=[]
    for f in sys.argv[4:]:
        z=pickle.load(open(f,'rb')); met|=set(z['met'])
    pool=[]
    while len(pool)<40:
        i=rng.randrange(163+434); f,i=('graphs2.txt',i) if i<163 else ('graphs.txt',i-163)
        try: a=adjacency(i,file=f)
        except AssertionError: continue
        N=masks(a); t=ktypes(N)
        if t is None or not all(k in rep for k in t): continue
        pool.append(N); new={rep[k] for k in t}-met
        if new: G.append(a); met|=new
    n=acc=0; last=T0; val=[1.0]*len(pool)
    while time.time()-T0<lim:
        n+=1; h=rng.choices(range(len(pool)),val)[0]; N=step(pool[h],rng); t=ktypes(N)
        if t is None or not all(k in rep for k in t): continue
        a=matrix(N); acc+=1; new={rep[k] for k in t}-met
        if new:
            if not allowed(a): continue
            G.append(a); met|=new; pool.append(N); val.append(1+len(new)); val[h]+=1
        else:
            if rng.random()<.5: pool[h]=N
            val[h]=max(.1,val[h]*.98)
        if time.time()-last>30: last=time.time(); print('steps',n,'accepted',acc,'graphs kept',len(G),'types met',len(met),'of',len(d['reps']),'allowed ones',len(met&good),'of',len(good),flush=True)
    pickle.dump(dict(graphs=G,met=met),open(out,'wb')); print('steps',n,'accepted',acc,'graphs kept',len(G),'types met',len(met),'of',len(d['reps']),'allowed ones',len(met&good),'of',len(good))
