"""union of the runs of compare.py: rows never met with a nonzero value, by line, with the degree pairs they belong to.   usage: untested.py RUN.pkl [RUN.pkl ...]"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; from compare import Rows
M=Model(); S=Rows(M); met={}; dev={}; graphs=Counter(); bad=0
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); graphs.update(d['kinds'])
    for k,s in d['stat'].items(): met.setdefault(k,set()).update(s['met']); dev[k]=max(dev.get(k,0),s['dev']); bad+=s['bad']
print('graphs',sum(graphs.values()),dict(graphs),'deviating rows',bad)
def degs(l,c):
    """degree pairs (or pooled classes) in the class of a row"""
    if l in ('swapped.py:apply:83','swapped.py:apply:77'): return ('partner',c[1]) if c[0]==0 else ('partner towards third context',c[1][1])
    if l in ('swapped.py:apply:90','swapped.py:apply:91'): return ('partner',c[1])
    return c
tot=Counter()
for k,l,R in S.R:
    miss=[r for r in R if r.index not in met.get((k,l),set())]; tot['rows']+=len(R); tot['met']+=len(R)-len(miss)
    print('%s %-27s rows %5d  met %5d  largest relative deviation %.1e'%(k,l,len(R),len(R)-len(miss),dev.get((k,l),0)))
    if miss and len(sys.argv)>1:
        C=Counter(repr(degs(l,S.cls[r.kind,r.index])) for r in miss); show=sorted(C.items(),key=lambda a:(-a[1],a[0])); print('      not met:',', '.join('%s%s'%(a,' x%d'%b if b>1 else '') for a,b in show[:14]),'...' if len(show)>14 else '')
print(dict(tot))
