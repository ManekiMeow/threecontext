"""leaf graphs of the bench's own generator, i.e. the graphs of config(seed,leaf=True); written to out/bench_leaf.npy with the seeds in out/bench_leaf.txt (about 20 s of CPU time each)
usage: leafgen.py SECONDS FIRST_SEED HOW_MANY"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; import time; t=time.time(); G=[]; seeds=[]; s=int(sys.argv[2])
while time.time()-t<float(sys.argv[1]) and len(G)<int(sys.argv[3]):
    try: G.append(adjacency(s,leaf=True)); seeds.append(s); np.save('out/bench_leaf.npy',np.array(G)); open('out/bench_leaf.txt','w').write(' '.join(map(str,seeds))); print(s,'%.0fs'%(time.time()-t),flush=True)
    except ValueError: print(s,'none',flush=True)
    s+=1
