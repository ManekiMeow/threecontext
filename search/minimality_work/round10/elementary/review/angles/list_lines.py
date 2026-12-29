import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
for (k,l),n in sorted(M.lines().items(), key=lambda t:(t[0][1],t[0][0])):
    print(k,l,n)
