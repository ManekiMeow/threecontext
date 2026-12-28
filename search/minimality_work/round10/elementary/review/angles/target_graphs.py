"""Maximal triangle-free (10,10,10) graphs that contain a prescribed pair type (own generator, to reach rare shapes).
usage: target_graphs.py SECONDS SEED OUT.pkl COVER.pkl...      COVER = outputs of numeric.py or earlier graph files (types met so far)
Construction: roots i=0 in A and j=1 in A or j=10 in B with prescribed neighbourhoods; random edges between the two other contexts that make every non-neighbour of
i and j blocked (so that i and j keep their degrees), then greedy completion in random order."""
import sys,time,pickle; T0=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from bench import types as ptypes, allowed
def key(t):
    dest,edge,d,e,m=t
    if dest==0: return ((0,0),(),((0,0,0),)+tuple((d[a]-m[a],e[a]-m[a],m[a]) for a in (0,1)))
    if edge: return ((0,1),((0,1),),((0,e[0]-1,0),(d[0]-1,0,0),(d[1],e[1],0)))
    return ((0,1),(),((0,e[0],0),(d[0],0,0),(d[1]-m[0],e[1]-m[0],m[0])))
def orbit(k):
    c,edge,n=k; out={k}
    if c[1]==0:
        s=lambda z:(z[1],z[0],z[2])
        for a in ((n[0],n[1],n[2]),(n[0],n[2],n[1])): out|={(c,edge,a),(c,edge,tuple(map(s,a)))}
    else: s=lambda z:(z[1],z[0],z[2]); out.add((c,edge,(s(n[1]),s(n[0]),s(n[2]))))
    return out
def build(k,rng):
    """one attempt; list of 30 neighbour masks or None"""
    c,edge,n=k; N=[0]*30
    def add(x,y): N[x]|=1<<y; N[y]|=1<<x
    ok=lambda x,y:x//10!=y//10 and not N[x]>>y&1 and not N[x]&N[y]
    i=0; j=1 if c[1]==0 else 10; cell={}
    for a in range(3):
        L=[y for y in range(10*a,10*a+10) if y not in (i,j)]; rng.shuffle(L); p=0
        for h in range(3): cell[a,h]=L[p:p+n[a][h]]; p+=n[a][h]
        cell[a,3]=L[p:]
        for y in cell[a,0]+cell[a,2]: add(i,y)
        for y in cell[a,1]+cell[a,2]: add(j,y)
    if edge: add(i,j)
    need=[]
    for r in (i,j):
        for y in range(30):
            if y//10==r//10 or N[r]>>y&1: continue
            need.append((r,y))
    rng.shuffle(need)
    fixed={i,j}
    for r,y in need:                              # y must get a common neighbour with r in the third context
        if N[r]&N[y]: continue
        z=[w for w in range(30) if N[r]>>w&1 and w//10 not in (r//10,y//10) and w not in fixed and y not in fixed and ok(w,y)]
        if not z: return None
        add(rng.choice(z),y)
    w=[rng.random()**rng.choice((1,2,3)) for _ in range(30)]; s=rng.choice((0,.5,1,2)); P=[(x,y) for x in range(30) for y in range(x+1,30) if x//10!=y//10]; rng.shuffle(P); P.sort(key=lambda p:rng.random()-s*(w[p[0]]+w[p[1]])*rng.random())
    for x,y in P:
        if ok(x,y):
            if x in fixed or y in fixed: return None
            add(x,y)
    return N
def matrix(N): return np.array([[bool(N[x]>>y&1) for y in range(30)] for x in range(30)])
if __name__=='__main__':
    lim,seed,out=float(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; rng=random.Random(seed); d=pickle.load(open(ROWS+'names.pkl','rb')); reps=d['reps']; rep={}
    for q in reps:
        for k in orbit(q): rep[k]=q
    met=set()
    for f in sys.argv[4:]:
        z=pickle.load(open(f,'rb')); met|=set(z['met']) if isinstance(z,dict) and 'met' in z else set()
    todo=[q for q in reps if q not in met]; rng.shuffle(todo); print('types',len(reps),'met before',len(met),flush=True); G=[]; fail=Counter(); rounds=0
    while time.time()-T0<lim and todo:
        rounds+=1; rest=[]
        for q in todo:
            if q in met: continue
            if time.time()-T0>lim: rest.append(q); continue
            hit=False
            for _ in range(4*rounds):
                k=rng.choice(sorted(orbit(q))); N=build(k,rng)
                if N is None: fail['construction']+=1; continue
                a=matrix(N)
                d_=a.reshape(30,3,10).sum(2); 
                if any(d_[x,c]<1 for x in range(30) for c in range(3) if c!=x//10): fail['degree 0']+=1; continue
                tt=ptypes(a)
                if not all(u in rep for u in tt): fail['type outside the model']+=1; continue
                if not allowed(a): fail['bench.allowed']+=1; continue
                G.append(a); met|={rep[u] for u in tt}; hit=q in met; break
            if not hit: rest.append(q)
        todo=rest; print('round',rounds,'graphs',len(G),'met',len(met),'left',len(todo),dict(fail),'%.0fs'%(time.time()-T0),flush=True)
    pickle.dump(dict(graphs=G,met=met),open(out,'wb'))
