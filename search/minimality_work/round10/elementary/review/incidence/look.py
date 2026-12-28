"""list the rows of the lines under review with their local variables"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *
M=Model()
for (k,l),n in sorted(M.lines().items()):
    if l.startswith('incidence'):
        R=M.rows(k,l); print(k,l,n,len(R),'sizes',Counter(len(r.form) for r in R) if k=='G' else Counter(len(r.form) for r in R).most_common(6))
        for r in R[:3]: print('   ',r.index,{a:b for a,b in r.loc.items() if len(str(b))<80})
