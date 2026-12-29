"""Reach the pair types that the random walk missed: change the neighbourhoods of one pair in a known graph to the wanted type, repair, complete (own generator).
usage: repair_graphs.py SECONDS SEED OUT.pkl EARLIER.pkl..."""
import sys,time,pickle; T0=time.time(); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from target_graphs import orbit,matrix
from walk_graphs import complete,ktypes,masks,PC,PAIRS
def pairkeys(N):
    """list of (key, i, j, order of the contexts)"""
    out=[]
    for i in range(30):
        A=i//10
        for j in range(30):
            if i==j: continue
            B=j//10
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]):
                n=[]
                for c in o:
                    x=(N[i]&~(1<<j))>>(10*c)&1023; y=(N[j]&~(1<<i))>>(10*c)&1023; n.append((PC[x&~y],PC[y&~x],PC[x&y]))
                out.append((((0,0) if A==B else (0,1),((0,1),) if N[i]>>j&1 else (),tuple(n)),i,j,o))
    return out
def dist(a,b): return sum(abs(x-y) for u,v in zip(a[2],b[2]) for x,y in zip(u,v)) if a[:2]==b[:2] else 99
def repair(N,i,j,o,cur,goal,rng):
    N=N[:]
    def cut(x,y): N[x]&=~(1<<y); N[y]&=~(1<<x)
    def join(x,y): N[x]|=1<<y; N[y]|=1<<x
    want={i:0,j:0}
    if goal[1]: want[i]|=1<<j; want[j]|=1<<i
    for a,c in enumerate(o):
        cells=[[],[],[],[]]
        for y in range(10*c,10*c+10):
            if y in (i,j): continue
            cells[(N[i]>>y&1)+2*(N[j]>>y&1)].append(y)
        for z in cells: rng.shuffle(z)
        tgt=[0,goal[2][a][0],goal[2][a][1],goal[2][a][2]]; free=[]
        for h in (1,2,3):
            while len(cells[h])>tgt[h]: free.append(cells[h].pop())
        free+=cells[0]; rng.shuffle(free); free.sort(key=lambda y:bin(N[y]).count('1')*rng.random())
        for h in (1,2,3):
            while len(cells[h])<tgt[h]:
                if not free: return None
                cells[h].append(free.pop())
        for h in (1,2,3):
            for y in cells[h]:
                if h&1: want[i]|=1<<y
                if h&2: want[j]|=1<<y
    for r in (i,j):
        for y in range(30):
            if y//10==r//10: continue
            if want[r]>>y&1:
                if not N[r]>>y&1: join(r,y)
            elif N[r]>>y&1: cut(r,y)
    for r in (i,j):
        for y in range(30):
            if want[r]>>y&1:
                z=N[r]&N[y]
                for v in range(30):
                    if z>>v&1: 
                        if v in (i,j) or y in (i,j): return None
                        cut(y,v)
    for _ in range(6):
        need=[(r,y) for r in (i,j) for y in range(30) if y//10!=r//10 and not N[r]>>y&1 and not N[r]&N[y]]
        if not need: break
        rng.shuffle(need)
        for r,y in need:
            if N[r]&N[y]: continue
            if y in (i,j): return None
            W=[w for w in range(30) if N[r]>>w&1 and w//10 not in (r//10,y//10) and w not in (i,j) and not any(N[q]>>w&1 and N[q]>>y&1 for q in (i,j))]
            if not W: return None
            w=min(W,key=lambda w:bin(N[w]&N[y]).count('1')+rng.random()); z=N[w]&N[y]
            for v in range(30):
                if z>>v&1:
                    a=rng.choice((w,y)); cut(a,v)
            join(w,y)
    else: return None
    complete(N,rng)
    return N
if __name__=='__main__':
    lim,seed,out=float(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; rng=random.Random(seed); d=pickle.load(open(ROWS+'names.pkl','rb')); rep={}
    for q in d['reps']:
        for k in orbit(q): rep[k]=q
    allow={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; good={q for q in d['reps'] if d['ids'][q,'r'] in allow}; met=set(); pool=[]; G=[]
    for f in sys.argv[4:]:
        z=pickle.load(open(f,'rb')); met|=set(z['met']); pool+=[masks(a) for a in z['graphs']]
    where={}                                    # key -> places in the pool
    def index(h):
        for k,i,j,o in pairkeys(pool[h]): 
            L=where.setdefault(k,[])
            if len(L)<6: L.append((h,i,j,o))
            elif rng.random()<.1: L[rng.randrange(6)]=(h,i,j,o)
    order=list(range(len(pool))); rng.shuffle(order)
    for h in order[-900:]: index(h)
    print('pool',len(pool),'met',len(met),'allowed ones',len(met&good),'%.0fs'%(time.time()-T0),flush=True)
    st=Counter(); last=time.time(); rounds=0
    while time.time()-T0<lim:
        rounds+=1; todo=[q for q in d['reps'] if q not in met]; rng.shuffle(todo); todo.sort(key=lambda q:q not in good); 
        if not todo: break
        for q in todo:
            if time.time()-T0>lim: break
            if q in met: continue
            cand=sorted(((dist(k,g),k,g) for g in orbit(q) for k in where if k[:2]==g[:2] and dist(k,g)<=3+rounds),key=lambda t:t[0]+rng.random())[:8]
            for dd,k,g in cand:
                h,i,j,o=rng.choice(where[k]); N=repair(pool[h],i,j,o,k,g,rng); st['tries']+=1
                if N is None: st['no repair']+=1; continue
                t=ktypes(N)
                if t is None: st['degrees']+=1; continue
                if not all(x in rep for x in t): st['type outside']+=1; continue
                new={rep[x] for x in t}-met
                a=matrix(N)
                if new and allowed(a): G.append(a); pool.append(N); index(len(pool)-1); met|=new; st['new graph']+=1
                if q in met: st['hit']+=1; break
            if time.time()-last>30: last=time.time(); print('round',rounds,dict(st),'graphs',len(G),'met',len(met),'allowed ones',len(met&good),'of',len(good),'%.0fs'%(time.time()-T0),flush=True)
    pickle.dump(dict(graphs=G,met=met),open(out,'wb')); print('end: graphs',len(G),'met',len(met),'of',len(d['reps']),'allowed ones',len(met&good),'of',len(good)); 
    miss=[q for q in good if q not in met]; print('allowed types not reached',len(miss)); [print('  ',q) for q in sorted(miss)[:40]]
