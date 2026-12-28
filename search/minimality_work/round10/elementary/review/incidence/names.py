import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *
M=Model(); C=Counter()
for q in M.ids:
    if isinstance(q[0],tuple): C['pair',q[0][0],bool(q[0][1]),q[1] if isinstance(q[1],str) else type(q[1]).__name__]+=1
    else: C[q[:2] if q[0] in ('four','d19') else q[:1]]+=1
for k,v in sorted(C.items(),key=str): print(k,v)
print(len(M.reps),Counter((q[0],bool(q[1])) for q in M.reps))
for k in ('four','incA'),('twice',),('four','nonedge_comm'),('four','comm_uz'),('four','C'),('four','X'),('four','edge_comm'),('four','word'):
    L=[q for q in M.ids if q[:len(k)]==k]; print(k,len(L),L[:3],L[-2:])
print(sorted({q[3:] for q in M.ids if q[:2]==('four','incA')}))
print(sorted({q[2] for q in M.ids if q[:1]==('twice',)}))
print(Counter(q[2] for q in M.ids if q[:2]==('four','incA')))
