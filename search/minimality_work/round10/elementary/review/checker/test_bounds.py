"""Test of apriori.py on formal configurations (bench.py): (a) a variable is 0 whenever none of the pair types of its class occurs, (b) value / (bound * probability of the class).
(a) must hold exactly.  (b) can exceed 1 because F is not positive on formal configurations; it only controls the scaling."""
import sys,collections,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
import mytypes as T, apriori as A
t=time.time(); M=Model(); names=[q[0] for q in M.ids if isinstance(q[0],tuple) and q[1:]==('r',)]; cl=A.Classes([k for n in names for k in T.images(n)]); info={}
for q,j in M.ids.items(): info[j]=(q,cl(q),A.bound(q),A.vanishes(q))
def kind(q):
    if isinstance(q[0],tuple): return 'pair:'+(q[1] if isinstance(q[1],str) else 'p' if len(q)==2 else 'diag' if q[1]==q[2] else 'root' if q[2] in(1,2) else 'cell')
    return ':'.join([str(q[0])]+([str(q[1])] if isinstance(q[1],str) else []))
worst=collections.defaultdict(float); live=collections.Counter(); bad=0; seen=collections.defaultdict(set)
jobs=[dict(seed=s) for s in range(1,6)]+[dict(seed=s,leaf=True) for s in range(20,29)]+[dict(seed=s,leaf=False) for s in range(40,46)]+[dict(seed=s,file='graphs2.txt') for s in range(0,150,25)]+[dict(seed=s,file='graphs.txt') for s in range(0,400,100)]; done=collections.Counter()
for job in jobs:
    try: cfg=config(**job)
    except ValueError as e: print(job,e,flush=True); continue
    done[(job.get('leaf'),job.get('file'))]+=1; done['with leaf']+=any(min(d)==1 for d in degree_classes(cfg)); x=M.x(cfg); _,freq,_=evalmodel.evaluate(cfg,{},M.reps)      # freq: probability of every name of a pair type
    for j,(q,c,(lo,hi),van) in info.items():
        if c is None: P=1.
        else:
            S=c[1]
            if isinstance(S,tuple): P=min(1.,sum(freq.get(k,0) for k in cl.root[S[3]])) if any(freq.get(k,0) for k in S[1]) and any(freq.get(k,0) for k in S[2]) else 0.
            else: P=sum(freq.get(k,0) for k in S)
        v=x[j]
        if P==0 or van:
            if abs(v)>1e-9: bad+=1; print('NOT ZERO',job,q,v) if bad<10 else None
            continue
        live[kind(q)]+=1; seen[kind(q)].add(j); r=max(v/(float(hi)*P) if hi else (9 if v>1e-9 else 0),v/(float(lo)*P) if lo else (9 if v<-1e-9*P else 0)); 
        if r>worst[kind(q)]: worst[kind(q)]=r
    print(job,'done %.0fs'%(time.time()-t),flush=True)
print('configurations',dict(done),'nonzero values of variables whose class does not occur:',bad)
for k in sorted(worst): print('  %-20s variables seen %6d  largest value/bound %.3f'%(k,len(seen[k]),worst[k]))
