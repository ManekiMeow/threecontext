import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
for (k,l),n in sorted(M.lines().items()):
    if 'edge_comm' in l or 'rootwords' in l:
        R=M.rows(k,l); sz=Counter(len(r.form) if k=='G' else 0 for r in R); print(k,l,n,dict(sz),'example loc',{a:b for a,b in list(R[0].loc.items())[:12]})
ids=M.ids; c=Counter()
for q in ids:
    if isinstance(q,tuple) and q[0]=='four': c[q[1]]+=1
print(c)
D=sorted({q[2] for q in ids if isinstance(q,tuple) and q[:2]==('four','comm_uz')}); print(len(D),D)
print(len(M.reps),'reps')
