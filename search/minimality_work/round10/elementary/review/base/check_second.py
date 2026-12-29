"""The entries of the blocks twice_split:arrow:29 that are new variables ('twice',d,(x,y)), and the zero entries among the nine leading vectors, for every class d <= reversed d, on synthetic
graphs (check_types.py) that contain an event of this class: stored form at the averages of evalmodel.py against the direct products of the nine vectors.   usage: check_second.py SECONDS SEED"""
import time; T0=time.time()
from check_num import *; import evalmodel,random
src=open('check_types.py').read(); a=src.index('CT=['); b=src.index('# entries of the large Gram blocks'); exec(src[a:b]); IDS={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}
T,seed=float(sys.argv[1]),int(sys.argv[2]); rng=random.Random(seed); R=M.rows('G','twice_split:arrow:29'); by=defaultdict(list)
for r in sorted(R,key=lambda r:r.index): by[r.loc['d']].append(r)
TW={i for q,i in M.ids.items() if q[0:1]==('twice',)}; names=sorted(M.reps); tested=defaultdict(int); dev=0; zero=0; graphs=0; entries_=defaultdict(set)
while time.time()-T0<T and (len(tested)<len(by) or min(tested.values())<3):
    want=min(by,key=lambda d:(tested[d] if d in tested else 0,rng.random())); L=[t for t in names if want in (degree(t,0),degree(t,1),degree(t,0)[::-1],degree(t,1)[::-1])]; g=build(rng.choice(L),rng)
    if g is None: continue
    cfg=evalmodel.Config(CT,*g); vals,_,miss=evalmodel.evaluate(cfg,IDS,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; v=Vectors(cfg); one=defaultdict(lambda:np.zeros((9,9))); graphs+=1
    for o in permutations(range(3)):
        D=[v.ctx[c] for c in o]
        for i in D[0]:
            nb=lambda Y:[y for y in Y if v.adj[i,y]]; S=lambda L:v.V[:,L].sum(1); SB,SC=S(nb(D[1])),S(nb(D[2])); PB,PC=v.P[o[1]],v.P[o[2]]; f=v.V[:,i]; one[len(nb(D[1])),len(nb(D[2]))]+=v.gram([f,SB,SC,PB@f,PC@f,PC@SB,PB@SC,PC@(PB@f),PB@(PC@f)])/6
    for d,Q in by.items():
        if d not in one: continue
        n=0
        for q,r in enumerate(Q):
            I=list(range(9)) if q==0 else [0,1,2,3,4,5,6,8] if q==1 else [0,2,1,4,3,6,5,7]
            for a_,p in enumerate(I):
                for b_,s in enumerate(I):
                    e=r.form[a_][b_]; w=one[d][p,s]
                    if not e: assert abs(w)<1e-12,(d,p,s,w); zero+=1
                    elif set(e)<=TW: assert len(e)==1; z=sum(c*x[i] for i,c in e.items()); dev=max(dev,abs(z-w)); n+=abs(w)>1e-9; entries_[d].add((q,a_,b_))
        assert dev<1e-10,(d,dev); tested[d]+=n>0
print('synthetic graphs',graphs,'classes',len(tested),'of',len(by),'each met at least',min(tested.values()),'times; entries that are new variables per class',sorted({len(z) for z in entries_.values()}),'largest deviation %.1e'%dev,'zero entries compared',zero,'%.0fs'%(time.time()-T0))
