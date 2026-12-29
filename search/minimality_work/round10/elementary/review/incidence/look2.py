import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *
M=Model()
R=M.rows('G','incidence_projection.py:build_degree:102')
r=[q for q in R if q.loc['h']==(3,3)][0]
n=len(r.form); print(n)
for c in range(9,14):
    print(c,'diag',list(M.names(r.form[c][c]).items())[:6],len(r.form[c][c]))
    for a in range(9): print('    ',a,list(M.names(r.form[a][c]).items())[:3],len(r.form[a][c]))
for l in ('incidence.py:apply:64','incidence.py:apply:72','incidence.py:apply:79'):
    for q in M.rows('G',l):
        print(l,len(q.form)); 
        for i in range(len(q.form)):
            for j in range(i,len(q.form)): print('   ',i,j,len(q.form[i][j]),list(M.names(q.form[i][j]).items())[:2])
