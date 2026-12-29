"""Which rows were never met with a nonzero value, and why.   usage: rest.py RUN.pkl [RUN.pkl ...]
(a) every pair type in the row has an event of degree pair (1,2) or (2,1): impossible by facts 2, 4, 7 (REPORT, section 2)
(b) products of overlaps of two different classes on the side on which the event has a single neighbour: identically zero
(c) the rest"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; from compare import Rows; from collections import defaultdict
M=Model(); S=Rows(M); met=defaultdict(set)
for f in sys.argv[1:]:
    for k,s in pickle.load(open(f,'rb'))['stat'].items(): met[k]|=s['met']
bad={(1,2),(2,1)}; has=lambda *d:any(tuple(x) in bad for x in d)
def deg(name):
    """degree pairs of the two events of a pair type"""
    c,ed,n=name; o=lambda a,s:n[a][s]+n[a][2]
    return ((o(1,0),o(2,0)),(o(1,1),o(2,1))) if c==(0,0) else ((o(1,0)+len(ed),o(2,0)),(o(0,1)+len(ed),o(2,1)))
def reason(l,c,r):
    if l=='pathcov.py:apply:63':                          # class: pooled degree pairs; (1,2) is a class of its own (degrees below four are not pooled)
        return 'a' if has(*c[0]) else 'c'
    if l in ('swapped.py:apply:83','swapped.py:apply:77','swapped.py:apply:90','swapped.py:apply:91'):
        if c[0]==0 and has(c[1]): return 'a'
        T={M.inv[i][0] for q in (r.form if r.kind=='G' else [[r.form]]) for e in q for i in e if isinstance(M.inv[i][0],tuple)}; return 'a' if T and all(has(*deg(t)) for t in T) else 'c'
    if l in ('wedges.py:apply:80',):
        d,a,b,cross=c
        if has(d): return 'a'
        if not cross and a!=b and d[0]==1: return 'b'
        return 'c'
    if l in ('pathcov.py:apply:28','pathcov.py:apply:30','wedges.py:apply:57','wedges.py:apply:63','wedges.py:apply:60'): return 'a' if has(c[0],c[1]) else 'c'
    if l in ('pathcov.py:apply:35','wedges.py:apply:82','wedges.py:apply:85','wedges.py:apply:90'):
        if has(c[0]): return 'a'
        if l[-2:] in('85','90') and c==((1,9),0): return 'a' # the single neighbour y of i in B has d_C(y)=10-9=1 (fact 7), class 0 means d_A(y)<=2, so d(y)=(2,1) or (1,1)
        return 'c'
    if l in ('wedges.py:apply:70','wedges.py:apply:101','swapped_twice.py:apply:42'): return 'a' if has(c) else 'c'
    return 'c'
tot=Counter(); rest=defaultdict(list)
for k,l,R in S.R:
    q=Counter()
    for r in R:
        if r.index in met[k,l]: continue
        w=reason(l,S.cls[r.kind,r.index],r); q[w]+=1; tot[w]+=1
        if w=='c': rest[k+' '+l].append(S.cls[r.kind,r.index])
    if q: print('%s %-27s not met %4d  (a) %4d  (b) %3d  (c) %3d'%(k,l,sum(q.values()),q['a'],q['b'],q['c']))
print('sum',dict(tot))
for l,v in rest.items(): print(l,v)
seen=set()
