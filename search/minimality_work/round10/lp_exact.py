"""Round multipliers (ye, yp, yb of lp.py) to integers and check them with the integer checker of the branch (verify_rank_two.verify: residual + error_cost). usage: exact.py TAG IN.npz OUT.json.gz"""
import sys,json,gzip,time,resource; import numpy as np
import os; S=os.environ.get('H33_WORK','.')+'/'; sys.path.insert(0,S+'split'); tag,inp,out=sys.argv[1:4]; args=json.load(open(S+f'split/{tag}.args.json')); sys.argv=['full.py']+args; import full
from verify import residual; from verify_rank_two import verify,error_cost
t=time.time(); s=full.model(); d=np.load(inp); D=10**14; sizes=[len(b) for b in s.blocks]; scale=lambda row:max(1,max(map(abs,row.values()),default=0))
eq=[int(round(float(y)*D))*D for y in d['ye']]; eq=[round(float(y)*2**60)*D**2//2**60 for y in d['ye']]; pos=[round(max(0.,float(y))*2**60)*D**2//2**60 for y in d['yp']]; F=[]; o=0; low=0.
for b in s.blocks:
    k=len(b); div=max(1,int((max(scale(c) for l in b for c in l)/32)**.5)); v=d['yb'][o:o+k*(k+1)//2]; o+=k*(k+1)//2; Y=np.zeros((k,k)); iu=np.tril_indices(k); Y[iu]=v; Y[iu[1],iu[0]]=v; Y=Y/div**2
    w,V=np.linalg.eigh(Y); low=min(low,w.min()); _,r=np.linalg.qr((V*np.sqrt(np.maximum(0,w))).T); F.append([[round(float(x)*D) for x in row[:i+1]] for i,row in enumerate(r.T)])
assert o==len(d['yb']); cert=dict(equalities=eq,nonnegative=pos,factors=F); print('rounded %.0fs'%(time.time()-t),'most negative eigenvalue',low,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
c,e=residual(s,cert); er=error_cost(s,e); print('constant %.6f leftover %.6f sum %.6f'%(c/D**2,er/D**2,(c+er)/D**2),'%.0fs'%(time.time()-t),flush=True)
if c+er<0:
    open(out,'wb').write(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0)); print('EXACT: no solution of the model'); verify(s,cert)
