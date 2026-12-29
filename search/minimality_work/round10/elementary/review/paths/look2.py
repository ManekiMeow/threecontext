import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
L=[l for l in sorted(M.lines()) if l[1].split(':')[0] in ('swapped.py','swapped_twice.py','pathcov.py','wedges.py')]
for k,l in L:
    R=M.rows(k,l)
    for r in (R[0],R[len(R)//2]):
        print(k,l,r.index,'loc=',{a:b for a,b in r.loc.items()})
        if k=='G': print('   size',len(r.form)); print('   ',[[list(M.names(e).items())[:2] for e in q[:3]] for q in r.form[:2]])
        else: print('   ',list(M.names(r.form).items())[:6])
