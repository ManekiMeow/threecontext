"""Full dimension-19 model; degree-type counts and common-neighbour statistics are forced to be a mixture of genuine triangle-free graphs.
A clearly positive shift would mean that one linear inequality on these statistics, true for every such graph, finishes dimension 19."""
import sys,pickle; from pathlib import Path
from coarse import *; sys.setrecursionlimit(10000)
from types import SimpleNamespace; from whole import problem; from model import Form,total; import run_whole,generate
tag,threads=sys.argv[1],int(sys.argv[2]); keys=[]
for f in sys.argv[3:]: keys+=pickle.load(open(f,'rb'))[3]
s=problem(dimension19=True,spectra=True); U=lambda t:tuple(sorted(t)); rows={}
for k,p in s.pairs.items():
    if not p.r: continue
    c=cat(k); m=135 if k[0]==(0,0) else 300; rows.setdefault(('c',c),Form()).add(p.r,m)
    if k[0]==(0,0): rows.setdefault(('t',U(p.degree())),Form()).add(p.r,30)
def fk(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
G=[]; seen=set()
for k in keys:
    if k in seen: continue
    seen.add(k); g=fk(k); v=coarse_graph(g); q={('c',c):round(x*(300 if c==EDGE or c>=len(SAME) else 135)) for c,x in enumerate(v) if x}
    for v0 in range(30): t=tuple(sorted(x.bit_count() for y,x in enumerate(g.n[v0]) if y!=v0//10)); q[('t',t)]=q.get(('t',t),0)+1
    G.append((k,q))
W=[s.var('graph',i) for i in range(len(G))]
for w in W: s.pos.append(w)
s.eq.append(total(W)-s.one)
for name in sorted(set(rows)|{n for _,q in G for n in q}):
    r=Form(); r.add(rows.get(name,Form()),1)
    for w,(_,q) in zip(W,G):
        if name in q: r.add(w,-q[name])
    s.eq.append(r)
print('graphs',len(G),'statistics',len(set(rows)|{n for _,q in G for n in q}),'variables',len(s.ids),'blocks',len(s.blocks),flush=True)
old=generate.solve
def solve(system,objective=None,refine=False,*,options=None): return old(system,objective,refine,options={**(options or {}),'max_threads':threads})
generate.solve=solve; R=S+'runs/'; pickle.dump([k for k,_ in G],open(R+f'hull_{tag}_graphs.pkl','wb'))
run_whole.explore(s,SimpleNamespace(normalize=True,penalty=5,regularization=1e-8,iterations=150,iterate=R+f'hull_{tag}.npz',certificate=Path(R+f'hull_{tag}.json.gz'),involution=False)); print('done',Path(R+f'hull_{tag}.json.gz').exists())
