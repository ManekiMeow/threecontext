import sys,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
t=time.time()
from bench import *
M=Model(); print('model',time.time()-t); 
for s in range(3):
    t=time.time(); c=config(s,leaf=[True,False,None][s]); t1=time.time(); x=M.x(c); t2=time.time()
    print(s,'config %.2f x %.2f'%(t1-t,t2-t1)); print(sorted(degree_classes(c)))
t=time.time(); c=config(3,file='graphs2.txt'); t1=time.time(); x=M.x(c); t2=time.time(); print('config %.2f x %.2f'%(t1-t,t2-t1)); print(sorted(degree_classes(c)))
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
