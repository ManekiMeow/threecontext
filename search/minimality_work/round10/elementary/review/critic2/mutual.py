"""Graphs with two adjacent events that are each other's single neighbours: do all other properties hold, and which types are outside the list?"""
from graphtypes import *; from graphtypes import _G
L=names(True); src=open('graphtypes.py').read(); g={}; s=src[src.index('def facts'):src.index("if __name__")]; s='\n'.join(l for l in s.split('\n') if 'mutual' not in l); exec(s,dict(np=np),g); other=g['facts']; n=Counter()
for k,l in enumerate(open(R10+'/graphs2.txt').read().split('\n')):
    if not l.strip(): continue
    r=[tuple(int(x,16) for x in w.split(',')) for w in l.split()]; a=np.zeros((30,30),bool)
    for i,m in enumerate(r):
        for c in range(3):
            for y in range(10):
                if m[c]>>y&1: a[i,10*c+y]=True
    if facts(a)=='mutual single neighbours': T=set(types(a)); print('graphs2.txt',k,'other properties:',other(a),'types outside:',len(T-L),sorted(T-L)[:2])
for k in range(400):
    _G['rnd'].seed(10**6+k); N=_G['graph'](); a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
    if facts(a)=='mutual single neighbours': n[other(a)]+=1
print('random graphs with mutual single neighbours, first other failure:',dict(n))
