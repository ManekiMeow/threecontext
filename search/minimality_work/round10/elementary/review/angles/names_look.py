import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
print(len(M.reps),'reps'); R=sorted(M.reps); print(R[:3],R[-3:])
kinds=Counter()
for q in M.ids:
    if isinstance(q,tuple) and q and isinstance(q[0],tuple): kinds['pair',len(q),q[1] if isinstance(q[1],str) else type(q[1]).__name__]+=1
    elif isinstance(q,tuple): kinds[q[0],q[1] if len(q)>1 and isinstance(q[1],str) else '']+=1
for k,v in sorted(kinds.items(),key=str): print(k,v)
c=Counter((r[0],r[1]) for r in R); print(c)
rep=R[0]
print([q for q in M.ids if isinstance(q,tuple) and q and q[0]==rep])
