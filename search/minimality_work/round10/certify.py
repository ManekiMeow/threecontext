"""Exact integer replay of the stored iterate of full.py: constant, leftover priced with error_cost of the rank-two certificate, after dropping negative leftovers on variables that a row of the model makes nonnegative.
usage: certify.py TAG [FILE.npz]    writes TAG.cert.json.gz if the integers prove infeasibility of the model"""
import sys,types,time,json,gzip,resource; import numpy as np
import os; tag=sys.argv[1]; S=os.environ.get('H33_WORK','.')+'/'; args=json.load(open(S+f'split/{tag}.args.json')); f=np.load(sys.argv[2] if len(sys.argv)>2 else S+f'split/{tag}.npz'); sys.argv=['full.py']+args
import full; from model import System; from generate import round_dual,scale; from verify import residual; from verify_rank_two import error_cost
t=time.time(); s=full.model(); keep=list(map(int,f['keep'])); rel=System(); rel.ids=dict(s.ids); u=rel.var('eps'); rel.eq=[s.eq[i] for i in keep]; rel.pos=[row+scale(row)*u for row in s.pos]
rel.blocks=[[[x+u if i==j else x for j,x in enumerate(row)] for i,row in enumerate(b)] for b in s.blocks]; div=[]
for k,b in enumerate(rel.blocks):
    w=max(scale(row) for line in b for row in line); d=max(1,int((w/32)**.5)); div.append(d)
    if d>1: rel.blocks[k]=[[{a:v/d**2 for a,v in c.items()} for c in line] for line in b]
print('built %.0fs'%(time.time()-t),'z0',f['z'][0],flush=True); assert f['z'][0]<0; cert=round_dual(rel,types.SimpleNamespace(z=f['z']),denominator=10**14); del rel
for d,rows in zip(div,cert['factors']):
    for r in rows: r[:]=[round(v/d) for v in r]
m=[0]*len(s.eq)
for i,y in zip(keep,cert['equalities'],strict=True): m[i]=y
cert['equalities']=m; print('rounded %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
D=10**28; c,e=residual(s,cert); e=dict(e); er=error_cost(s,e); fl=10*sum(map(abs,e.values())); print(f'constant {c/D:.6f} sharper error {er/D:.6f} flat error {fl/D:.3f} sum {(c+er)/D:.6f} %.0fs'%(time.time()-t),flush=True)
one=set()
for row in s.pos:
    q=[(i,v) for i,v in row.items() if v]
    if len(q)==1 and q[0][0] and q[0][1]>0: one.add(q[0][0])
for b in s.blocks:
    for k in range(len(b)):
        q=[(i,v) for i,v in b[k][k].items() if v]
        if len(q)==1 and q[0][0] and q[0][1]>0: one.add(q[0][0])
e2={i:(0 if i in one and v<0 else v) for i,v in e.items()}; er2=error_cost(s,e2); ok=c+er2<0
print(f'with the sign rule ({len(one)} variables): sharper error {er2/D:.6f} sum {(c+er2)/D:.6f}','PROVED IMPOSSIBLE (exact integers)' if ok else 'not separated','%.0fs'%(time.time()-t),flush=True)
open(S+f'split/{tag}.cert.json.gz' if ok else S+f'split/{tag}.nocert.json.gz','wb').write(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))
