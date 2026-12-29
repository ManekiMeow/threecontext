"""the same tests on many graphs (greedy cover of the pair types), with the share of (row, variable) pairs whose variable was nonzero in one of the graphs.  usage: t_cover.py SECONDS FIRST STEP what"""
from own import *; import time, t_class, t_eq, t_twice, t_pair, t_types, t_base; from pool import names
T,first,step,what=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; t0=time.time()
S=[names([sum(1<<j for j in range(30) if a[i,j]) for i in range(30)]) for a in COV]; left=set().union(*S); order=[]
while left:
    k=max(range(len(COV)),key=lambda q:len(S[q]&left)); order.append(k); left-=S[k]
M=Model(); R=Report(); nz=np.zeros(max(M.ids.values())+1,bool); seen=set(); done=0; run={'class':[t_class.run2,t_eq.run4,t_twice.run,t_pair.run],'types':[t_types.run],'base':[t_base.run3]}[what]
for n in order[first::step]:
    if time.time()-t0>T: break
    cfg=cfg_of(COV[n],1000+n); x=M.x(cfg); nz|=abs(x)>1e-12; seen|=S[n]; done+=1
    for f in run: f(n,M,R,cfg=cfg)
print(what,'graphs',done,'types met',len(seen),'of',len(M.reps),'%.0fs'%(time.time()-t0)); bad={k:v for k,v in R.r.items() if v[3]}; print('statements compared',sum(v[0] for v in R.r.values()),'nonzero',sum(v[1] for v in R.r.values()),'largest relative deviation %.1e'%max(v[2] for v in R.r.values()),'deviating',bad)
pickle.dump((nz,seen,{k:list(v) for k,v in R.r.items()}),open('cover_%s_%d.pkl'%(what,first),'wb'))
