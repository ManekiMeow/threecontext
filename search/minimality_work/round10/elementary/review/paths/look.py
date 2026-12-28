"""overview of the stored rows of this part"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
L=[l for l in sorted(M.lines()) if l[1].split(':')[0] in ('swapped.py','swapped_twice.py','pathcov.py','wedges.py')]
for k,l in L:
    R=M.rows(k,l); sizes=Counter(len(r.form) for r in R)
    print(k,l,'rows',len(R),'block sizes / number of terms:',dict(sorted(sizes.items())) if k=='G' else (min(sizes),max(sizes)))
