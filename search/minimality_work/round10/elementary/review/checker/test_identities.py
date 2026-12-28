"""The three ingredients of apriori.py that use the zeros of the graph, on formal configurations (bench.py):
 (a) cell = complete neighbourhood of a root s in one context:  10 Re<S|f_s> averages to the same value as 10 p_s;   (b) moment of adjacent pairs with both marks = 1/10;   (c) the variables of vanishes() are 0."""
import sys,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
import apriori as A
t=time.time(); M=Model(); whole=[(j,M.ids[q[0],q[2]-1]) for q,j in M.ids.items() if isinstance(q[0],tuple) and len(q)==3 and q[2] in (1,2) and not isinstance(q[1],str) and A.whole(q[0],A.cells(q[0][2])[q[1]-3],q[2]-1)]
zero=[j for q,j in M.ids.items() if A.vanishes(q)]; mom=M.ids['moment',(0,1),((0,1),),(0,1)]; worst=[0.,0.,0.]; live=set(); n=0; size=0.
for job in [dict(seed=s) for s in (1,2,3)]+[dict(seed=s,leaf=True) for s in (20,21,22,26,27,28)]+[dict(seed=s,file='graphs2.txt') for s in (0,50,100)]:
    try: x=M.x(config(**job),moments=n<3)
    except ValueError: continue
    n+=1
    for j,k in whole:
        worst[0]=max(worst[0],abs(x[j]-x[k]))
        if abs(x[k])>1e-9: live.add(j); size=max(size,abs(x[k]))
    if n<=3: worst[1]=max(worst[1],abs(x[mom]-.1))
    worst[2]=max([worst[2]]+[abs(x[j]) for j in zero])
print('configurations',n,'%.0fs'%(time.time()-t)); print('(a) entries',len(whole),'of these nonzero in some configuration',len(live),'(largest value %.2f), largest difference %.1e'%(size,worst[0])); print('(b) largest deviation from 1/10: %.1e'%worst[1]); print('(c) variables',len(zero),'largest value %.1e'%worst[2])
