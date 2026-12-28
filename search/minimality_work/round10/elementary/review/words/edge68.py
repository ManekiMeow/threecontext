"""Line 68 for the edge classes that no graph of pool.pkl contains (most of them have an event with degrees 1 and 2, which cannot occur in a realization).
Graphs that are triangle-free but not maximal: root i=0 in A with degrees d, partner j=10 in B with degrees h, the other edges random, pair graphs connected. The rows of line 68 use only variables of the edge class,
so they can be tested on such graphs although other pair types are missing in the model.   usage: edge68.py SECONDS"""
import sys,time,pickle,random; t0=time.time(); W0='/tmp/claude-0/s/787916103361/scratchpad/review'; sys.path[:0]=[W0,W0+'/words']
from bench import *; from graphs import MASK,PAIRS,pc,matrix,classes
M=Model(); rows={(r.loc['d'],r.loc['h']):r for r in M.rows('G','edge_commutator.py:build:68')}; pool=pickle.load(open(W0+'/words/pool.pkl','rb')); met=set()
for N in pool: met|=classes(N)
todo=sorted(set(rows)-met); print('edge classes not in the pool',len(todo),flush=True); rnd=random.Random(5); done={}; dev=0
def plant(d,h):
    N=[0]*30
    def add(i,j): N[i]|=1<<j; N[j]|=1<<i
    A,B,C=[list(range(10*c,10*c+10)) for c in range(3)]; c=rnd.sample(C,d[1]+h[1])
    for y in [10]+rnd.sample(B[1:],d[0]-1)+c[:d[1]]: add(0,y)
    for y in rnd.sample(A[1:],h[0]-1)+c[d[1]:]: add(10,y)
    P=PAIRS[:]; rnd.shuffle(P)
    for a,b in P:
        if {a,b}&{0,10} or N[a]>>b&1 or N[a]&N[b]: continue
        add(a,b)
    for a in range(3):
        for b in range(a):
            seen=new=1<<10*a
            while new:
                x=0
                while new: l=new&-new; x|=N[l.bit_length()-1]; new^=l
                new=x&(MASK[a]|MASK[b])&~seen; seen|=new
            if pc(seen)<20: return None
    return N
ids={q:i for q,i in M.ids.items() if isinstance(q,tuple) and (q[:2] in(('four','edge_comm'),('d19','square'),('d19','half_product')) or isinstance(q[0],tuple))}
for d,h in todo:
    if time.time()-t0>float(sys.argv[1]): break
    for _ in range(4000):
        N=plant(d,h)
        if N is None: continue
        try: cfg=config(rnd.randrange(10**6),a=matrix(N))
        except AssertionError: continue
        break
    else: print('no graph for',d,h); continue
    vals,_,_=evalmodel.evaluate(cfg,ids,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); F,p,ad=cfg.F,cfg.p,cfg.adj; s=np.sqrt(p); H=F/np.outer(s,s); W=np.zeros((5,5)); cnt=0
    P=[np.diag((np.arange(30)//10==a).astype(float))@H for a in range(3)]; deg=lambda i,a:int(ad[i,10*a:10*a+10].sum())
    for a in range(3):
        for b in range(3):
            if a==b: continue
            c=3-a-b
            for i in range(10*a,10*a+10):
                if (deg(i,b),deg(i,c))!=d: continue
                g=np.eye(30)[:,i].astype(complex); u,v=P[b]@g,P[c]@g; vec=(g,None,u-P[a]@u,v-P[a]@v,P[c]@u)
                for j in range(10*b,10*b+10):
                    if ad[i,j] and (deg(j,a),deg(j,c))==h: cc=np.array([s[i]*s[j] if y is None else H[j,:]@y for y in vec]); W+=np.real(np.outer(cc.conj(),cc))/6; cnt+=1
    r=rows[d,h]; v=M.value(r,x); e=abs(v-W).max(); assert cnt and e<1e-9*(1+M.scale(r,x)),(d,h,cnt,v,W); dev=max(dev,e); done[d,h]=cnt
print('classes tested',len(done),'of',len(todo),'largest deviation %.1e'%dev,'%.0fs'%(time.time()-t0)); pickle.dump(done,open(W0+'/words/edge68.pkl','wb'))
