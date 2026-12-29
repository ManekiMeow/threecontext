"""Rows of classes that no admissible graph has shown so far. Zeros of the graph and row sums are enough for the identities of the REPORT, so they can be tested on triangle-free graphs that violate
one of the other conditions (maximality, no twins, at most one event with a single neighbour, Hall). Every pair type of the model that is missing in the runs is planted: the two events get exactly the
prescribed neighbours, the rest of the graph is filled greedily. The same for the products z_a z_b of wedges.py:80 (centre and two neighbours prescribed).
The model has no variables for pair types that are not in its list; rows whose class contains such a pair are skipped (function affected) and not counted as tested.
usage: planted.py SECONDS OUT.pkl RUN.pkl [RUN.pkl ...]"""
import time; T0=time.time()
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; from compare import Rows,compare; from orbits import images; from witness import direct,five,clip34,clip4; from collections import defaultdict; import copy
CTX=[list(range(10*c,10*c+10)) for c in range(3)]; rev=lambda d:d[::-1]
def degrees(key):
    c,ed,n=key; o=lambda a,s:n[a][s]+n[a][2]; e=len(ed)
    return ((o(1,0),o(2,0)),(o(1,1),o(2,1))) if not c[1] else ((o(1,0)+e,o(2,0)),(o(0,1)+e,o(2,1)))
def add(a,u,v): a[u,v]=a[v,u]=True
def pick(rng,pool,k): return [int(x) for x in rng.permutation(pool)[:k]]
def plant(key,rng):
    """adjacency with a pair (i,j) of type key and the list of the events whose neighbourhoods are fixed"""
    (_,dest),ed,n=key; a=np.zeros((30,30),bool); i=0; j=1 if not dest else 10
    for c in range(3):
        pool=[v for v in CTX[c] if v not in (i,j)]; pool=pick(rng,pool,len(pool)); q=0
        for s in range(3):
            for v in pool[q:q+n[c][s]]:
                if s in (0,2): add(a,i,v)
                if s in (1,2): add(a,j,v)
            q+=n[c][s]
    if ed: add(a,i,j)
    return a,[i,j]
def wedge(d,ca,cb,cross,rng):
    """centre i=0 in A with degree pair d, a neighbour y in B of class ca, a second one in B (or one in C) of class cb"""
    D=[(x,y) for x in range(1,10) for y in range(1,10) if x+y<=10 and x+y>2]
    for _ in range(200):
        a=np.zeros((30,30),bool); NB=pick(rng,CTX[1],d[0]); NC=pick(rng,CTX[2],d[1]); [add(a,0,v) for v in NB+NC]; y=NB[0]; w=NC[0] if cross else (NB[1] if d[0]>1 else None)
        if w is None: return None
        e=[x for x in D if five(*x)==ca and x[1]<=10-d[1]]; f=[x for x in D if five(*x)==cb and x[1]<=10-(d[0] if cross else d[1])]
        if not e or not f: return None
        e=e[rng.integers(len(e))]; f=f[rng.integers(len(f))]; A=[v for v in CTX[0] if v]
        for v in pick(rng,A,e[0]-1): add(a,y,v)
        for v in pick(rng,[v for v in CTX[2] if v not in NC],e[1]): add(a,y,v)
        for v in pick(rng,A,f[0]-1): add(a,w,v)
        for v in pick(rng,[v for v in (CTX[1] if cross else CTX[2]) if v not in (NB if cross else NC)],f[1]): add(a,w,v)
        if not (np.linalg.matrix_power(a.astype(int),3)).trace(): return a,[0,y,w]
def fill(a,fixed,rng):
    a=a.copy(); P=[(u,v) for u in range(30) for v in range(u) if u//10!=v//10 and u not in fixed and v not in fixed]; rng.shuffle(P)
    for u,v in P:
        if not a[u,v] and not (a[u]&a[v]).any(): add(a,u,v)
    return a
def usable(a):
    for A in range(3):
        for B in range(A):
            I=np.r_[10*A:10*A+10,10*B:10*B+10]; m=a[np.ix_(I,I)]; v=np.zeros(20,bool); v[0]=True
            for _ in range(20): v=v|(m@v)
            if not v.all(): return False
    return True
def affected(cfg,listed):
    """classes of rows that contain a pair whose type is not in the list of the model"""
    out=set(); un=0
    for A in range(3):
        for B in range(3):
            if A==B: continue
            C=3-A-B; dg=lambda v,x,y:(int(cfg.adj[v,CTX[x]].sum()),int(cfg.adj[v,CTX[y]].sum()))
            for i in CTX[A]:
                d=dg(i,B,C)
                for dest,J in ((0,CTX[A]),(1,CTX[B])):
                    for j in J:
                        if i==j: continue
                        n=[]
                        for Y in (A,B,C):
                            s=[0,0,0]
                            for y in CTX[Y]:
                                if y not in (i,j):
                                    k=int(cfg.adj[i,y])+2*int(cfg.adj[j,y])
                                    if k: s[k-1]+=1
                            n.append(tuple(s))
                        edge=bool(cfg.adj[i,j]); key=((0,dest),((0,1),) if edge else (),tuple(n))
                        if key in listed: continue
                        un+=1; e=dg(j,B,C) if not dest else dg(j,A,C); m=tuple(z[2] for z in n[1+dest:]); q=(dest,e if not dest else (0,e[1]),m,tuple(map(clip34,d)))
                        for z in ((q,(0,)+tuple(rev(w) for w in q[1:])) if not dest else (q,)):
                            out|={('swapped.py:apply:83',z),('swapped.py:apply:77',z),('swapped.py:apply:90',z[:2]),('swapped.py:apply:91',z[:2])}
                        out|={('swapped.py:apply:89',None),('swapped_twice.py:apply:43',None)}
                        for u in (d,rev(d)): out|={('swapped_twice.py:apply:42',u),('pathcov.py:apply:35',(u,0)),('pathcov.py:apply:35',(u,1)),('wedges.py:apply:101',u)}
                        if edge:                        # lines 90 and 91 also sum over edges {y,j}: an unlisted edge type changes the rows with the degrees of either end
                            dj=dg(j,A,C); out|={(l,z) for l in ('swapped.py:apply:90','swapped.py:apply:91') for z in ((0,d),(0,rev(d)),(1,(0,d[0])),(0,dj),(0,rev(dj)),(1,(0,dj[0])))}
                            for u in (d,rev(d)): out|={('wedges.py:apply:70',u),('wedges.py:apply:82',(u,False)),('wedges.py:apply:82',(u,True))}|{(l,(u,x)) for l in ('wedges.py:apply:85','wedges.py:apply:90') for x in range(5)}
                            out|={('pathcov.py:apply:71',None),('wedges.py:apply:130',None),('wedges.py:apply:132',None)}
                        elif dest: out|={('pathcov.py:apply:63',(tuple(sorted((tuple(map(clip4,d)),tuple(map(clip4,e))))),m[0])),('pathcov.py:apply:71',None)}
                        if not edge:
                            x,y=(five(*d),five(*e)) if not dest else (five(*rev(d)),five(*rev(e)))
                            for l in ('wedges.py:apply:130','wedges.py:apply:132'): out|={(l,(dest,x,y)),(l,(dest,y,x))}
    return out,un
if __name__=='__main__':
    limit=float(sys.argv[1]); M=Model(); S=Rows(M); rng=np.random.default_rng(7); from compare import prepare101; prepare101(S)
    listed=set().union(*(images(q) for q in M.reps)); assert len(listed)==13406
    met=defaultdict(set)
    for f in sys.argv[3:]:
        for k,s in pickle.load(open(f,'rb'))['stat'].items(): met[k]|=s['met']
    seen=set()
    for f in ('out/cover.npy','out/bench_leaf.npy'):
        for a in np.load('/tmp/claude-0/s/787916103361/scratchpad/review/paths/'+f): seen|=set(types(a))
    unseen=sorted(listed-seen,key=repr); print('listed',len(listed),'seen',len(listed&seen),'seen but not listed',len(seen-listed),'to plant',len(unseen),flush=True)
    todo=[('type',k) for k in unseen]; W80=[S.cls[r.kind,r.index] for k,l,R in S.R if l=='wedges.py:apply:80' for r in R if r.index not in met[k,l]]; todo+=[('wedge',c) for c in W80]
    stat={}; used=[]; kinds=Counter(); fail=Counter(); done=set(); full=S.R
    for kind,t in todo:
        if time.time()-T0>limit: fail['time']+=1; continue
        if kind=='type' and t in done: continue
        ok=False
        for _ in range(60):
            q=plant(t,rng) if kind=='type' else wedge(*t,rng)
            if q is None: break
            a=fill(*q,rng)
            if usable(a): ok=True; break
        if not ok: fail[kind+(' impossible' if q is None else ' not usable')]+=1; continue
        C,F=gram(a,rng); cfg=evalmodel.Config(C,a,F); assert not np.linalg.matrix_power(a.astype(int),3).trace()
        ids={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; vals,freq,miss=evalmodel.evaluate(cfg,ids,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1
        bad,un=affected(cfg,listed); done|=set(types(a)); S.R=[(k,l,[r for r in R if (l,None) not in bad and (l,S.cls[r.kind,r.index]) not in bad]) for k,l,R in full]
        S.F=cfg.F; W=direct(cfg); W=defaultdict(dict,W); compare(S,x,W,stat,'%s %s'%(kind,t)); used.append((kind,t)); kinds['planted '+kind]+=1
    S.R=full
    for k,l,R in full:
        if (k,l) in stat: stat[k,l]['rows']=len(R)
    print('configurations',len(used),dict(kinds),'not made',dict(fail),'%.0fs'%(time.time()-T0)); new=0
    for k,l,R in full:
        s=stat.get((k,l)); 
        if s: g=len(s['met']-met[k,l]); new+=g; print('%s %-27s compared with nonzero value %5d, of these new %4d, still open %4d, largest relative deviation %.1e, deviating %d'%(k,l,len(s['met']),g,len(R)-len(s['met']|met[k,l]),s['dev'],len(s['bad'])))
    for (k,l),s in stat.items():
        for b in s['bad'][:3]: print('  BAD',k,l,str(b)[:700])
    pickle.dump(dict(stat={k:dict(rows=s['rows'],met=s['met'],dev=s['dev'],low=s['low'],bad=len(s['bad'])) for k,s in stat.items()},graphs=used,kinds=kinds),open(sys.argv[2],'wb'))
