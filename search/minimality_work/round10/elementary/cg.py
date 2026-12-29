"""Column generation on pair types. usage: cg.py MODEL ACTIVE.txt TAG ROUNDS ADD THREADS PROCS [drop=..]   After each round the violating types are added (worst two per pair of degree classes and kind first)."""
import price; from price import *
name,act,tag,rounds,add,thr,procs=sys.argv[1:8]; o=dict(a.split('=') for a in sys.argv[8:]); drop=tuple(o['drop'].split(',')) if o.get('drop') else (); m=load(name); L=local(m); K={int(x) for x in open(o['keep']).read().split()} if o.get('keep') else set(m.types); A=sorted({int(x) for x in open(act).read().split()}&K); bsz=int(o.get('first',0)); kind=lambda k:('same','cross','edge')[k[0][1]+bool(k[1])] if isinstance(k[0],tuple) else str(k[:2])
for rd in range(int(rounds)):
    t0=time.time(); s,ye,yp,yb,x,zero=master(m,A,int(thr),drop); np.savez(f'cg_{tag}.npz',ye=ye,yp=yp,yb=yb,x=x,act=np.array(A),shift=s); open(f'cg_{tag}.txt','w').write(' '.join(map(str,A))); r=leftover(m,ye,yp,yb); price.G=(m,L,r); S=set(A)
    with Pool(int(procs)) as P: R=P.map(solve,[t for t in m.types if t in K and t not in S],chunksize=40)
    c0=abs(r[0]); v={t:(a/c0 if a==a else -1e3) for t,a,*_ in R}; w=np.array(list(v.values())); seen=defaultdict(int); first=[];rest=[]
    for t in sorted(v,key=v.get):
        if v[t]>-.01: break
        k,a,b=m.types[t]; q=(k[0],bool(k[1]),*sorted((min(a,a[::-1]),min(b,b[::-1])))); seen[q]+=1; (first if seen[q]<=2 else rest).append(t)
    new=(first+rest)[:int(add)]; print('round',rd,'active',len(A),'shift %.3e'%s,'violating (0.01/1/100/1e4)',[int((w<-a).sum()) for a in (.01,1,100,1e4)],'worst %.1e'%w.min(),'adding',len(new),'%.0fs'%(time.time()-t0),flush=True); A=sorted(S|set(new))
    if not new or s<2e-9: break
