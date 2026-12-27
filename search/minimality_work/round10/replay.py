"""Exact integer replay of the stored dual of 'at least 30 irregular same-context pairs' for other thresholds K, with the sharper bound of the leftover (error_cost of Astra's rank-two certificate) and with the flat bound 10.
usage: replay.py K1 K2 ...   writes irr_atleast_K.json.gz for each K that passes"""
import sys,types,time,json,gzip,resource; import numpy as np
import os; S=os.environ.get('H33_WORK','.')+'/'; R=os.environ['DEGREE30']; sys.path.insert(0,R); sys.setrecursionlimit(10000)
from whole import problem; from model import System,total; from generate import round_dual,scale; from generate_projections import select_equations; from verify import residual; from verify_rank_two import error_cost
t=time.time(); s=problem(dimension19=True,spectra=True); bad=lambda p:(lambda b,c:(b==c==0) or b>1 or c>1)(p.counts[1][2],p.counts[2][2])
irr=135*total(p.r for p in s.rows(0) if bad(p)); s.pos.append(irr-30*s.one); f=np.load(S+'runs/irr_n30.npz'); keep=list(map(int,f['keep'])); print('built',len(s.ids),'%.0fs'%(time.time()-t),flush=True)
rel=System(); rel.ids=dict(s.ids); u=rel.var('eps'); rel.eq=[s.eq[i] for i in keep]; rel.pos=[row+scale(row)*u for row in s.pos]
rel.blocks=[[[x+u if i==j else x for j,x in enumerate(row)] for i,row in enumerate(b)] for b in s.blocks]; div=[]
for k,b in enumerate(rel.blocks):
    w=max(scale(row) for line in b for row in line); d=max(1,int((w/32)**.5)); div.append(d)
    if d>1: rel.blocks[k]=[[{a:v/d**2 for a,v in c.items()} for c in line] for line in b]
ans=types.SimpleNamespace(z=f['z']); cert=round_dual(rel,ans,denominator=10**14)
for d,rows in zip(div,cert['factors']):
    for r in rows: r[:]=[round(v/d) for v in r]
m=[0]*len(s.eq)
for i,y in zip(keep,cert['equalities'],strict=True): m[i]=y
cert['equalities']=m; print('rounded %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
D=10**28
for K in map(int,sys.argv[1:]):
    s.pos[-1]=irr-K*s.one; c,e=residual(s,cert); er=error_cost(s,e); fl=10*sum(map(abs,e.values())); ok=c+er<0
    print(f'at least {K}: constant {c/D:.6f} sharper error {er/D:.6f} flat error {fl/D:.3f} sum {(c+er)/D:.6f}','PROVED IMPOSSIBLE (exact integers)' if ok else 'not separated','%.0fs'%(time.time()-t),flush=True)
    if ok: open(S+f'split/irr_atleast_{K}.json.gz','wb').write(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))
