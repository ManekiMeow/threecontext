from bench import *; import time
for s in range(4):
    for leaf in (True,False):
        t=time.time()
        try: c=config(s,leaf=leaf); print(s,leaf,'edges',int(c.adj.sum())//2,'%.1fs'%(time.time()-t),flush=True)
        except ValueError: print(s,leaf,'none %.1fs'%(time.time()-t),flush=True)
