import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
L=M.lines()
for k,l in [('E','elem.py:counts:99'),('E','elem.py:counts:100'),('I','elem.py:build:93'),('I','elem.py:counts:102'),('I','elem.py:counts:103'),('I','elem.py:problem:110'),('I','elem.py:profile:75'),('I','elem.py:profile:81'),('I','elem.py:profile:84'),('I','elem.py:profile:87'),('G','marginals.py:capacity:83'),('I','marginals.py:capacity:82'),('E','fan.py:apply:127')]:
    R=M.rows(k,l); print(k,l,L[k,l],len(R)); r=R[len(R)//2]; print('   loc',str(r.loc)[:900]); print('   form',str(M.names(r.form if k!='G' else r.form[0][0]))[:500])
print(len(M.ids),len(M.reps))
