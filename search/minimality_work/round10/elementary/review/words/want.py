import sys,pickle; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); W={(r.loc['d'],r.loc['h']) for r in M.rows('G','edge_commutator.py:build:68')}; print(len(W)); pickle.dump(W,open('/tmp/claude-0/s/787916103361/scratchpad/review/words/want.pkl','wb'))
# which edge classes with d<=h exist in principle: d_C+h_C<=10, leaves
D=sorted((a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1); P=set()
for d in D:
    for h in D:
        if d<=h and d[1]+h[1]<=10 and not d[0]==h[0]==1 and all(u[0]!=1 or v[1]==10-u[1] for u,v in ((d,h),(h,d))): P.add((d,h))
print('possible',len(P),'equal to the list of the model',P==W, sorted(P-W)[:5],sorted(W-P)[:5])
