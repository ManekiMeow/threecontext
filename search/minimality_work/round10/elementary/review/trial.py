import time; t=time.time()
from bench import *
M=Model(); print('loaded %.1fs'%(time.time()-t),len(M.lines()),'lines'); c=config(int(sys.argv[1]),file=sys.argv[2] if len(sys.argv)>2 else None,leaf=None if len(sys.argv)>2 else True); print('graph %.1fs'%(time.time()-t)); x=M.x(c); print('evaluated %.1fs'%(time.time()-t),flush=True)
bad=Counter(); n=nz=0
for (k,l) in sorted(M.lines()):
    if k!='E' or l.startswith('model.py'): continue
    for r in M.rows(k,l):
        n+=1; s=M.scale(r,x); nz+=s>1e-9
        if abs(M.value(r,x))>1e-8*(1+s): bad[l]+=1
print('equations',n,'nonzero',nz,'fail',dict(bad),'%.1fs'%(time.time()-t))
r=[q for q in M.rows('G','pathcov.py:apply:30') if M.scale(q,x)>0]; print(len(r)); q=r[0]; print(q.loc); print(np.round(M.value(q,x),4)); print(list(M.names(q.form[0][0]).items())[:3])
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
