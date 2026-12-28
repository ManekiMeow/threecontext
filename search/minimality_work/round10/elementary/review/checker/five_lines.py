"""The five lines that are neither refused nor assigned to a referee: values on formal configurations, largest |value| relative to the size of the terms"""
import sys,time,collections; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
t=time.time(); M=Model(); L=['coupled.py:apply:132','edge_commutator.py:build:82','edge_commutator.py:build:85','edge_commutator.py:build:140','rootwords.py:root:161']; rows={l:M.rows('E',l) for l in L}
for l in L: print(l,len(rows[l]),'rows; first:',M.names(rows[l][0].form) if len(rows[l][0].form)<9 else '%d terms'%len(rows[l][0].form))
worst=collections.defaultdict(float); live=collections.defaultdict(set); n=0
for job in [dict(seed=s) for s in (1,2,3)]+[dict(seed=s,leaf=True) for s in (20,21,26,27,28)]+[dict(seed=s,file='graphs2.txt') for s in (0,50,100)]:
    try: cfg=config(**job)
    except ValueError: continue
    x=M.x(cfg); n+=1
    for l in L:
        for r in rows[l]:
            c=M.scale(r,x)
            if c>1e-9: worst[l]=max(worst[l],abs(M.value(r,x))/c); live[l].add(r.index)
print('configurations',n,'%.0fs'%(time.time()-t))
for l in L: print(l,'rows with nonzero terms',len(live[l]),'largest relative value %.1e'%worst[l])
