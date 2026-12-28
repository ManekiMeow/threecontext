import time; t=time.time()
from entries import *
from bench import Model
M=Model(); E=Entries(M); print('%.1fs'%(time.time()-t),len(E.types),'variables with a proper class',sum(k!=v for k,v in E.canon.items()))
n=0
for t0 in E.types[::50]:
    L=vectors(t0)
    for u in L:
        for v in L: a=E.ip(t0,u,v); assert a==E.ip(t0,v,u); n+=1
print(n)
import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
