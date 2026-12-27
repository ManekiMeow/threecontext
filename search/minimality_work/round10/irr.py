"""Averaged model with fixed degree counts plus: at least N0 of the 135 same-context pairs are irregular (no common neighbour, or >=2 on a side)."""
import sys; from coarse import *; import counts as CT
kind,tag,Ns,spec=sys.argv[1:5]; n={tuple(map(int,k.split(','))):int(v) for k,v in (x.split(':') for x in spec.split('/'))}
co=np.zeros(NC+1); co[CO['s',0,0]]=-1
for q in SAME:
    if q[1]>1: co[CO[('s',)+q]]=-1
for N in Ns.split(','):
    cuts=[] if int(N)==0 else [(co,-int(N)/135)]
    eps,x,d,cl=CT.run_counts(kind,n,f'{tag} N0={N}',cuts=cuts); R=coarse_point(d,{i:x.get(i,0.) for i in cl}); print(f'   {tag} N0={N}: shift {eps:.3e}, irregular pairs {-135*float(R@co):.1f}, one on each side {135*R[CO["s",1,1]]:.1f}',flush=True)
