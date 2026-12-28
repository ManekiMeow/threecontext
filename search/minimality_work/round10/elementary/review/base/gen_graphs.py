"""random maximal triangle-free (10,10,10) graphs of the bench, cached as pickles.  usage: gen_graphs.py OUT.pkl leaf|any FIRSTSEED COUNT SECONDS"""
import sys,time,pickle,os; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); os.environ.setdefault('OMP_NUM_THREADS','1')
from bench import adjacency
out,mode,s0,n,T=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]); t=time.time(); L={}
for s in range(s0,s0+n):
    if time.time()-t>T: break
    try: L[s]=adjacency(s,leaf=True if mode=='leaf' else None)
    except ValueError: continue
    pickle.dump(L,open(out,'wb')); print(s,'%.0fs'%(time.time()-t),flush=True)
print('done',len(L),'%.0fs'%(time.time()-t))
