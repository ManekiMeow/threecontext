"""Fix all pair-profile frequencies of the averaged model to those of ONE given graph and test feasibility."""
import sys, json, time, pickle, itertools
from collections import defaultdict
from fractions import Fraction as F
import os; R=os.environ['DEGREE30']; sys.path.insert(0,R)
S=os.environ.get('H33_WORK','.')+'/'
from model import Form, System, total
def load(name):
    f,i=(name.split(':')+['0'])[:2]
    if f.endswith('.json'):
        d=json.load(open(f)); 
        if isinstance(d,dict): d=d['edges']
        if len(d)==30 and all(isinstance(x,list) for x in d) and any(len(x)!=2 for x in d): return [set(x) for x in d]
        E=[set() for _ in range(30)]
        for a,b in d: E[a].add(b); E[b].add(a)
        return E
    t=list(map(int,open(f).read().splitlines()[int(i)].split())); E=[set() for _ in range(30)]
    for a,b in zip(t[::2],t[1::2]): E[a].add(b); E[b].add(a)
    return E
def maximal(E):
    """Complete to a maximal triangle-free graph between the contexts, greedily, keeping side degrees small."""
    E=[set(x) for x in E]
    while True:
        c=[(max(len(E[a]),len(E[b])),a,b) for a in range(30) for b in range(a+1,30) if a//10!=b//10 and b not in E[a] and not E[a]&E[b]]
        if not c: return E
        _,a,b=min(c); E[a].add(b); E[b].add(a)
def frequencies(E):
    f=defaultdict(F)
    N=lambda i,x:{w for w in E[i] if w//10==x}
    for A,B,C in itertools.permutations(range(3)):
        for i in range(10*A,10*A+10):
            for j in range(10*A,10*A+10):
                if i!=j:
                    n=[(0,0,0)]+[(len(N(i,x)-N(j,x)),len(N(j,x)-N(i,x)),len(N(i,x)&N(j,x))) for x in (B,C)]
                    f[(0,0),(),tuple(n)]+=F(1,540)
            for j in range(10*B,10*B+10):
                e=((0,1),) if j in E[i] else ()
                n=((0,len(N(j,A)-{i}),0),(len(N(i,B)-{j}),0,0),(len(N(i,C)-N(j,C)),len(N(j,C)-N(i,C)),len(N(i,C)&N(j,C))))
                f[(0,1),e,n]+=F(1,600)
    return f
def fix(s,E):
    """Return (reduced system, report). Variables of absent profiles vanish; frequencies become constants."""
    f=frequencies(E); val={0:F(1)}; names=set(); missing=[]
    for k,x in f.items():
        p=s.pairs.get(k)
        if p is None or not p.r: missing.append(k); continue
        (i,c),=p.r.items(); val[i]=x/c
    present=set(); 
    inv={i:k for k,i in s.ids.items()}
    prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
    present={inv[i][0] for i in val if i and prof(inv[i])}
    for k,i in s.ids.items():
        if prof(k) and k[0] not in present: val[i]=F(0)
    return val,missing
