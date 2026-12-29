"""Round multipliers of polish.py to integers and check them exactly. usage: roundE.py DIM19 IN.npz OUT.json.gz KEEP.txt [leaf [COUNT.json]]"""
import sys,json,gzip,time,resource; import numpy as np; t=time.time(); dim,inp,out,keep=sys.argv[1:5]
import checkE; s=checkE.model(bool(int(dim)),*sys.argv[5:6]); d=np.load(inp); D=10**14; print('model %.0fs'%(time.time()-t),flush=True); K={int(x) for x in open(keep).read().split()}; cons=checkE.conditions(s); zero=checkE.vanish(s,cons,K); count=json.load(open(sys.argv[6])) if len(sys.argv)>6 else None; zero=checkE.vanish(s,cons,K-checkE.exclude(s,cons,zero,count)) if count else zero; live=lambda f:any(c and j not in zero for j,c in f.items()); print('zeros %.0fs'%(time.time()-t),flush=True)
I=lambda y:round(float(y)*2**60)*D**2//2**60; eq={i:I(y) for i,y in enumerate(d['ye']) if y and live(s.eq[i])}; pos={i:I(max(0.,float(y))) for i,y in enumerate(d['yp']) if y>0 and live(s.pos[i]) and checkE.line(s.pos.tags[i]) not in checkE.UNCHECKED}; F={}; o=0; low=0.; Yb=d['yb']; print('rows %.0fs'%(time.time()-t),flush=True)
for n,b in enumerate(s.blocks):
    k=len(b); v=Yb[o:o+k*(k+1)//2]; o+=k*(k+1)//2
    if not v.any(): continue
    on=[a for a in range(k) if live(b[a][a])]
    if not on: continue
    Y=np.zeros((k,k)); iu=np.tril_indices(k); Y[iu]=v; Y[iu[1],iu[0]]=v; Y=Y[np.ix_(on,on)]; w,V=np.linalg.eigh(Y); low=min(low,w.min()); _,r=np.linalg.qr((V*np.sqrt(np.maximum(0,w))).T); L=np.zeros((k,len(on))); L[on]=r.T
    G=[[0]*(a+1) for a in range(k)]                      # lower triangular factor with zero rows for the events that vanish
    for x,a in enumerate(on):
        for y,c in enumerate(on[:x+1]): G[a][c]=round(float(r[y,x])*D)
    F[n]=G
assert o==len(Yb); cert=dict(equalities={i:y for i,y in eq.items() if y},nonnegative={i:y for i,y in pos.items() if y},factors=F); cert.update(dict(counting=count) if count else {}); cert=json.loads(json.dumps(cert)); print('rounded %.0fs'%(time.time()-t),'most negative eigenvalue %.1e'%low,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
c,e,z=checkE.check(s,cert,K); N=D**2*checkE.ONE; print('variables that vanish',z,'constant %.6f leftover %.6f sum %.6f'%(c/N,e/N,(c+e)/N),'%.0fs'%(time.time()-t),flush=True)
if c+e<0: open(out,'wb').write(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0)); print('EXACT: no solution of the model on these',len(K),'pair types',flush=True)
