"""pair types of the model as targets of walk2: lines  dest edge d0 d1 e0 e1 m1 m2  (m1,m2 common neighbours in the second and third context, dest 1: only m2)"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); L=[]
for (c,edge,n) in M.reps:
    d,e=[tuple(z[i]+z[2]+int(bool(edge) and c[1-i]==t) for t,z in enumerate(n) if c[i]!=t) for i in (0,1)]
    L.append((c[1],int(bool(edge)))+d+e+(n[1][2],n[2][2]))
L.sort(); print(len(L),Counter(q[:2] for q in L)); open('/tmp/claude-0/s/787916103361/scratchpad/review/words/targets.txt','w').write('\n'.join(' '.join(map(str,q)) for q in L if q[0]==0 or q[1])+'\n')
