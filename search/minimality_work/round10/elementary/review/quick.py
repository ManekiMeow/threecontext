from bench import *; import time
for f in ('graphs.txt','graphs2.txt','regular.txt'):
    n=len(open(R10+'/'+f).read().split('\n'))-1; ok=0; t=time.time()
    for k in range(min(n,40)):
        try: adjacency(k,file=f); ok+=1
        except AssertionError: pass
    print(f,n,'usable among the first 40:',ok,'%.1fs'%(time.time()-t),flush=True)
for s in range(4):
    for leaf in (True,False):
        t=time.time()
        try: c=config(s,leaf=leaf); print(s,leaf,'edges',int(c.adj.sum())//2,'%.1fs'%(time.time()-t),flush=True)
        except ValueError: print(s,leaf,'none %.1fs'%(time.time()-t),flush=True)
