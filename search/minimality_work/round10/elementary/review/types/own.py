"""Own description of the averaged variables of a pair type, written from the definitions in evalmodel.py (not from model.py / projections.py).

For a name q=((0,t),edge,counts) and an ordered pair (i,j) of that type there are the vectors
   'psi', 'i', 'j' (f_i, f_j),  ('S',X,m) sum of the f_y over the events y of context X in class m (1: adjacent to i only, 2: to j only, 3: both),
   ('P',s,X,m) sum of g_y<g_y|f_s> over the same class, s in 'ij', X not the context of i or j, m contains s.
entry(q,u,v) = {variable name: 1} or {} : the variable that is defined in evalmodel.py as the average of 10 Re<u|v> times the indicator of the type.
It uses only:
   <psi|f_s>=|f_s|^2, <psi|S>=|S|^2, <P_s|f_s>=|P_s|^2, <P_s|psi>=<P_s|S>=<f_s|S>, <P_s|f_s'>=<P_s|P_s'> for m=3 and 0 else,
   zero products: different events of one context, classes that share a neighbour (triangle-free), nonadjacent events;
   the averages do not change if i and j or the two free contexts exchange their names."""
import pickle,sys
from collections import Counter,defaultdict
from enumerate_types import every,flip,swap,degrees,orbit,leaf,SCR
names=pickle.load(open(SCR+'/review/rows/names.pkl','rb')); IDS=names['ids']; REPS=names['reps']; INV={i:q for q,i in IDS.items()}
ALL=every(set())                       # all names that have a variable in the model
def rename(q,f,x):
    """(name, map of the vectors) after exchanging roles (f) and/or free contexts (x)"""
    t=q[0][1]; r=q
    if x: r=swap(r)
    if f: r=flip(r)
    def m(u):
        if u=='psi': return u
        if u in('i','j'): return {'i':'j','j':'i'}[u] if f else u
        *h,X,c=u
        if x: X={0:0,1:2,2:1}[X]
        if f and t==1: X={0:1,1:0,2:2}[X]
        if f and c!=3: c=3-c
        if h[0]=='P' and f: h=['P',{'i':'j','j':'i'}[h[1]]]
        return (*h,X,c)
    return r,m
MAP={}                                 # name -> (representative, map from vectors of the name to vectors of the representative)
for q in REPS:
    t=q[0][1]
    for f in (0,1):
        for x in ((0,1) if t==0 else (0,)):
            r,m=rename(q,f,x)
            if r in MAP: continue
            # vectors of r -> vectors of q: exchanging roles and names are involutions that commute
            back=rename(r,f,x); assert back[0]==q; MAP[r]=(q,back[1])
assert set(MAP)==set(ALL),(len(MAP),len(ALL))
def cells(q): return [(X,m) for X in range(3) for m in (1,2,3) if q[2][X][m-1]]
_num={}
def numbers(q):
    """positions of the vectors as in evalmodel.py: psi 0, i 1, j 2, cells from 3 on in lexicographic order, then the projections"""
    if q not in _num:
        d={'psi':0,'i':1,'j':2}; C=cells(q)
        for h,(X,m) in enumerate(C,3): d['S',X,m]=h
        n=3+len(C)
        for X,m in C:
            if X in (0,q[0][1]): continue
            for s,b in (('i',1),('j',2)):
                if m&b: d['P',s,X,m]=n; n+=1
        _num[q]=d
    return _num[q]
bit={'i':1,'j':2}
def rep_entry(q,u,v):
    """for a representative"""
    n=numbers(q); t=q[0][1]; e=bool(q[1]); var=lambda *k:{(q,)+k:1}; ctx={'i':0,'j':t}
    kind=lambda w:'psi' if w=='psi' else 'f' if w in('i','j') else w[0]
    order={'psi':0,'f':1,'S':2,'P':3}
    if order[kind(u)]<order[kind(v)] or kind(u)==kind(v) and kind(u) in 'SP' and n[u]<n[v]: u,v=v,u
    ku,kv=kind(u),kind(v)
    if ku=='psi': return {(q,'r'):10}
    if ku=='f':
        if kv=='psi' or u==v: return var(0 if u=='i' else 1)
        return var('x') if e else {}
    if ku=='S':
        _,X,m=u
        if kv=='psi' or u==v: return var(n[u],n[u])
        if kv=='f': return var(n[u],bit[v]) if m&bit[v] else {}
        _,Y,k=v
        return {} if X==Y or m&k else var(n[u],n[v])
    _,s,X,m=u
    if kv=='psi' or v==('S',X,m): return var(n['S',X,m],bit[s])
    if u==v: return var('norm',0 if s=='i' else 1,n['S',X,m])
    if kv=='f': return rep_entry(q,u,u) if v==s else var('cross',X) if m==3 else {}
    if kv=='S':
        _,Y,k=v
        return {} if X==Y or m&k else var('entry',n[u],n[v])
    _,s2,Y,k=v
    if (X,m)==(Y,k): return var('cross',X)
    return {} if X==Y or m&k else var('entry',n[u],n[v])
_cache={}
def entry(q,u,v):
    """form in variable numbers"""
    k=(q,u,v)
    if k not in _cache:
        r,m=MAP[q]; _cache[k]={IDS[a]:c for a,c in rep_entry(r,m(u),m(v)).items()}
    return _cache[k]
def freq(q): return {IDS[MAP[q][0],'r']:1}
class F(dict):
    def plus(s,o,c=1):
        for i,x in o.items(): s[i]=s.get(i,0)+c*x
        return s
def clean(f): return {i:c for i,c in f.items() if c}
def N(q,s,X):
    """neighbours of s (='i' or 'j') in context X as a list of vectors whose sum is N_X(s)"""
    t=q[0][1]; out=[('S',Y,m) for Y,m in cells(q) if Y==X and m&bit[s]]
    if q[1] and s=='i' and X==t: out.append('j')
    if q[1] and s=='j' and X==0: out.append('i')
    return out
def PR(q,s,X):
    """P_X f_s as a list of vectors, X a context without i and j"""
    assert X not in (0,q[0][1]); return [('P',s,X,m) for Y,m in cells(q) if Y==X and m&bit[s]]
def inner(q,U,V):
    f=F()
    for u in U:
        for v in V: f.plus(entry(q,u,v))
    return f
BYDEG=defaultdict(list)
for q in ALL: BYDEG[q[0][1],degrees(q)[0]].append(q)
DEG=sorted({d for (t,d) in BYDEG if t==0})
