import sys,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
t=time.time(); M=Model(); print('load %.2f'%(time.time()-t))
for s,l,f in ((1,None,None),(2,True,None),(3,False,None),(5,True,None),(7,None,'graphs.txt'),(9,None,'graphs2.txt')):
    t=time.time(); c=config(s,leaf=l,file=f); a=time.time()-t; t=time.time(); x=M.x(c); print(s,l,f,'config %.2f x %.2f'%(a,time.time()-t),sorted(Counter(tuple(int(c.adj[i,c.ctx[q]].sum()) for q in range(3) if q!=i//10) for i in range(30)).items()),flush=True)
