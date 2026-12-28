import sys,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); t=time.time()
from bench import *
M=Model(); print('load %.1f'%(time.time()-t)); 
for s in range(3):
    t=time.time(); c=config(s,leaf=[None,True,False][s]); print('cfg %.1f'%(time.time()-t)); t=time.time(); x=M.x(c); print('x %.1f'%(time.time()-t)); t=time.time(); x=M.x(c,moments=True); print('x mom %.1f'%(time.time()-t))
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
