"""number of stored rows of this part"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); L={k:v for k,v in M.lines().items() if k[1].split(':')[0] in ('swapped.py','swapped_twice.py','pathcov.py','wedges.py')}; print(sum(L.values()),'rows in',len(L),'lines'); print({k:sum(v for (a,l),v in L.items() if a==k) for k in 'EIG'})
