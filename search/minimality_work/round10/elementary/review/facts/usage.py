"""How the facts enter the model: every row of the code lines that carry an input fact is compared with the averaged statement of the fact, computed directly from F, p, adj.
For a pair type the row must be (positive factor) * sum over (order, i, j) of this type of weight * [slack of the fact for (i,j)], weight 1/540 (same context) or 1/600.
32 graphs: 24 random maximal ones, most of them with one to three leaves, 8 stored. Formal configurations: the identity must hold, the slack may have any sign."""
import sys,os; HERE='/tmp/claude-0/s/787916103361/scratchpad/review/facts'; sys.path[:0]=['/tmp/claude-0/s/787916103361/scratchpad/review']
from bench import *; from itertools import permutations; from math import comb; from fractions import Fraction as Q; from collections import defaultdict; import time; sys.path[:0]=[HERE]; import graphs as G
t0=time.time(); M=Model(); print('model',time.time()-t0,flush=True); ns={}; exec(open(HERE+'/caps.py').read().split("if __name__")[0],ns); CAP=ns['table']()
def cap10(d):
    a,b=sorted(d); v=CAP[a,b][0]; return min(v,Q(2,5)) if a==1 else v
def pairs(cfg):
    out=defaultdict(list); A=cfg.adj
    for perm in permutations(range(3)):
        X=[cfg.ctx[a] for a in perm]
        for i in X[0]:
            for dest in (0,1):
                for j in X[dest]:
                    if i==j: continue
                    cnt=[]; com=[]
                    for Y in X:
                        t=[[],[],[]]
                        for y in Y:
                            if y!=i and y!=j:
                                k=int(A[i,y])+2*int(A[j,y])
                                if k: t[k-1].append(y)
                        cnt.append(tuple(map(len,t))); com.append(t[2])
                    out[(0,dest),((0,1),) if A[i,j] else (),tuple(cnt)].append((i,j,1/(60*(9 if dest==0 else 10)),com))
    return out
tup=lambda n:tuple(map(tuple,n)); LINES=('elem.py:profile:75','elem.py:profile:81','elem.py:profile:84','elem.py:profile:87','projections.py:pair_block:112'); rows=defaultdict(lambda:defaultdict(list)); num={}
for l in LINES:
    R=M.rows('I',l); num[l]=len(R)
    for r in R: rows[l][((0,0),(),tup(r.loc['counts'])) if l.startswith('proj') else (tuple(r.loc['c']),tup(r.loc['edges']),tup(r.loc['n']))].append(r)
other={l:M.rows('I',l) for l in ('elem.py:build:93','elem.py:counts:102','elem.py:counts:103','elem.py:problem:110')}
hit=defaultdict(set); worst=defaultdict(float)
def test(l,r,x,want):
    v=M.value(r,x); worst[l]=max(worst[l],abs(v-want))
    if abs(want)>1e-12 or abs(v)>1e-12: hit[l].add(r.index)
def graphs(n,seed):
    """n configurations on random maximal graphs with facts 2, 4, 6 (generator of graphs.py)"""
    rnd=random.Random(seed)
    while n:
        lv=[(10*c+rnd.randrange(10),rnd.choice([v for v in range(30) if v//10!=c])) for c in rnd.sample(range(3),rnd.choice((0,1,1,2,3)))]; N=G.balanced(rnd,lv)
        if not G.good(N): continue
        a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
        try: cfg=config(rnd.randrange(10**6),a=a)
        except AssertionError: continue                 # a pair graph is not connected: row sums cannot be solved
        n-=1; yield cfg
def everything():
    yield from graphs(int(sys.argv[1]) if len(sys.argv)>1 else 24,77)
    for k in range(4): yield config(5*k,file='graphs2.txt'); yield config(40*k,file='graphs.txt')
for s,cfg in enumerate(everything()):
    print(s,'%.0fs'%(time.time()-t0),'leaves',sum(min(int(cfg.adj[i,cfg.ctx[a]].sum()) for a in range(3) if a!=i//10)==1 for i in range(30)),end='; ',flush=True)
    x=M.x(cfg); by=pairs(cfg); p=cfg.p; t=10*p
    for k,L in by.items():
        n=k[2]
        for r in rows['elem.py:profile:75'].get(k,[]): test('elem.py:profile:75',r,x,sum(w*(16-9*t[i]-9*t[j]) for i,j,w,C in L))
        for q,r in enumerate(rows['projections.py:pair_block:112'].get(k,[])): test('projections.py:pair_block:112',r,x,sum(w*(10-9*t[(i,j)[q]]-t[(j,i)[q]]) for i,j,w,C in L))
        for r in rows['elem.py:profile:87'].get(k,[]):
            a,b,h=r.loc['a'],r.loc['b'],r.loc['i']-1; assert cap10(tuple(r.loc['typ']))==Q(a,b); test('elem.py:profile:87',r,x,sum(w*(a-b*t[(i,j)[h]]) for i,j,w,C in L))
        for r in rows['elem.py:profile:81'].get(k,[]):
            a,b=r.loc['a'],r.loc['b']; m=n[a][2]; u=10-sum(n[b]); need=m-sum(comb(u,z) for z in range(3,u+1)); assert need>0; low=sum(int(cfg.adj[y,L[0][0]]) for y in L[0][3][a])
            test('elem.py:profile:81',r,x,sum(w*((150*sum(1-9*p[y] for y in C[a])-10*need) if u!=1 else (250*sum(1-9*p[y] for y in C[a])-160)) for i,j,w,C in L))
        seq=0
        for r in rows['elem.py:profile:84'].get(k,[]):
            h=0 if r.loc['x']==1 else 1; first=seq%2==0; seq+=1; test('elem.py:profile:84',r,x,sum(w*((10-4*t[(i,j)[h]]-9*t[(j,i)[h]]) if first else (128-125*t[(i,j)[h]]-99*t[(j,i)[h]])) for i,j,w,C in L))
    leaves=0
    D=lambda i,a:int(cfg.adj[i,cfg.ctx[a]].sum()); leaf=[min(D(i,a) for a in range(3) if a!=i//10)==1 for i in range(30)]; far={i:sum(t[j] for j in cfg.ctx[i//10] if j!=i and not (cfg.adj[i]&cfg.adj[j]).any()) for i in range(30)}
    acc=defaultdict(float); cnt=defaultdict(float)
    for perm in permutations(range(3)):
        for i in cfg.ctx[perm[0]]:
            d=(D(i,perm[1]),D(i,perm[2])); acc[d]+=(10-9*t[i]-far[i])/60
            for f,v in ((0,1),(1,t[i])): cnt[d,f,'A']+=v*(1-sum(leaf[j] for j in cfg.ctx[perm[0]] if j!=i))/60; cnt[d,f,'B']+=v*(1-sum(leaf[j] for j in cfg.ctx[perm[1]]))/60; cnt[d,f,'C']+=v*(1-sum(leaf[j] for j in cfg.ctx[perm[2]]))/60
    for r in other['elem.py:build:93']: test('elem.py:build:93',r,x,acc.get(tuple(r.loc['d']),0))
    seq=defaultdict(int)
    for r in other['elem.py:counts:102']: d=tuple(r.loc['d']); q=seq[d]; seq[d]+=1; test('elem.py:counts:102',r,x,cnt.get((d,q,'A'),0))
    seq=defaultdict(int)
    for r in other['elem.py:counts:103']: d=tuple(r.loc['d']); q=seq[d]; seq[d]+=1; test('elem.py:counts:103',r,x,cnt.get((d,q//2,'BC'[q%2]),0))
    test('elem.py:problem:110',other['elem.py:problem:110'][0],x,sum(leaf)-1)
print('\ngraphs',s+1,'%.0fs'%(time.time()-t0)); num.update({l:len(r) for l,r in other.items()})
import typelist; ok=typelist.mine(); allowed={l:sum(len(v) for k,v in R.items() if k in ok) for l,R in rows.items()}
for l in num: print('%-32s rows %5d (%s of allowed pair types), met with a nonzero value %5d, largest deviation %.1e'%(l,num[l],allowed.get(l,'-'),len(hit[l]),worst[l]))
