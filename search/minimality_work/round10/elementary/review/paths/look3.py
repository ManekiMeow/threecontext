import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
for r in sorted(M.rows('I','swapped.py:apply:90'),key=lambda r:len(r.form))[:14]: print(r.index,M.names(r.form))
print()
for r in M.rows('G','pathcov.py:apply:71'):
    for a in (0,1):
        for b in (a,1): 
            f=M.names(r.form[a][b]); print(a,b,len(f),Counter(k[:2] for k in f)); 
r=M.rows('G','pathcov.py:apply:71')[0]
print([ (k,v) for k,v in M.names(r.form[0][0]).items() if k[1]!='pathcov'][:80])
print([ (k,v) for k,v in M.names(r.form[0][1]).items() if k[1]!='pathcov'][:80])
print([ (k,v) for k,v in M.names(r.form[1][1]).items() if k[1]!='pathcov'][:80])
