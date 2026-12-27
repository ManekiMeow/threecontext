"""Is a relaxed point's vector of pair-profile frequencies a mixture of genuine graphs? Frank-Wolfe with local search."""
import sys; from cg import *; from scipy.optimize import nnls
def target_leaf(npz,kind,n):
    from leaf import restricted; s=restricted(kind,n); x=np.load(npz)['x']; d=pickle.load(open(kind+'.pkl','rb')); return d,{d['ids'][k]:float(x[i]) for k,i in s.ids.items() if isinstance(k[0],tuple) and k[1]=='r'}
def target_full(npz,kind):
    x=np.load(npz)['x']; d=pickle.load(open(kind+'.pkl','rb')); return d,{i:float(x[i]) for k,i in d['ids'].items() if isinstance(k[0],tuple) and len(k)>1 and k[1]=='r'}
def climb(P,c,g,secs,rnd,T0):
    """maximize sum c_k f_k(G) by annealing over maximal triangle-free graphs with allowed profiles only"""
    val=lambda h:(lambda o:None if o is None else sum(x*c.get(i,-CMIN) for i,x in o.items()))(classes(P,h))
    s=val(g); 
    if s is None: s=-9e9
    best=(s,g); t0=time.time(); n=0
    while time.time()-t0<secs:
        n+=1; T=T0*(1-(time.time()-t0)/secs)+1e-9; h=g.copy(); ed=[(a,10*x+b) for a in range(30) for x in range(a//10+1,3) for b in range(10) if h.n[a][x]>>b&1]
        if rnd.random()<.5:
            for a,b in rnd.sample(ed,rnd.choice((1,1,2))): h.flip(a,b)
        else:
            a=rnd.randrange(30); b=rnd.choice([w for w in range(30) if w//10!=a//10]); t=3-a//10-b//10
            if not h.edge(a,b):
                for w in range(10):
                    if (h.n[a][t]&h.n[b][t])>>w&1: h.flip(rnd.choice((a,b)),10*t+w)
                h.flip(a,b)
        h.complete(rnd); v=val(h)
        if v is None: continue
        if v>=s or rnd.random()<np.exp((v-s)/T): g,s=h,v
        if s>best[0]: best=(s,g)
    return best,n
if __name__=='__main__':
    mode,seed,rounds,secs=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); rnd=random.Random(seed)
    if mode=='escape': d,r=target_leaf(S+'single/cert_escape.npz','none',{(3,4):9,(3,3):10,(2,5):5,(2,4):5,(2,6):1})
    else: d,r=target_full(S+f'runs/d19_{mode}.npz',mode)
    P=d['pairs']; r={i:max(v,0) for i,v in r.items()}; K=sorted(r); ix={i:k for k,i in enumerate(K)}
    cls={}                                    # number of labelled profiles represented by each class variable
    for k,(f,_,_) in P.items():
        if f: cls[next(iter(f))]=cls.get(next(iter(f)),0)+1
    same={i for k,(f,_,_) in P.items() if f and k[0]==(0,0) for i in f}; R=np.array([r[i] for i in K]); tot=[sum(r[i]*cls[i] for i in K if (i in same)==b) for b in (True,False)]; print(mode,'classes',len(K),'total mass same/other context',tot)
    w=np.array([cls[i] for i in K]); D=np.sqrt(w/(R+1e-4)); pool=[]; F=[]
    for g in json.load(open('good.json')):
        h=Gr([set(x) for x in g[5]]); c=classes(P,h)
        if c and all(i in ix for i in c): pool.append(h); v=np.zeros(len(K)); [v.__setitem__(ix[i],x) for i,x in c.items()]; F.append(v)
    CMIN=1.; print('usable archived graphs',len(pool)); dist0=np.sqrt((D*R)@(D*R)); t0=time.time()
    if not pool: pool=[Gr([set(x) for x in g[5]]) for g in json.load(open('good.json')) if g[0] in ('escape12','376d857a16afac905cd3')]; F=[]
    for it in range(rounds):
        if F:
            A=np.array(F).T*D[:,None]; big=1e3; sol,_=nnls(np.vstack([A,big*np.ones(len(F))]),np.append(D*R,big)); m=np.array(F).T@sol; keep=sol>1e-9
        else: m=np.zeros(len(K)); sol=np.array([]); keep=np.array([],bool)
        res=D*D*(R-m); c={i:float(x) for i,x in zip(K,res)}; dist=np.sqrt((D*(R-m))@(D*(R-m))); gap=float(res@R); cur=max((float(res@v) for v in F),default=-9e9)
        if it%5==0 or it==rounds-1: print(f'round {it} {time.time()-t0:.0f}s graphs used {int(keep.sum())} relative distance {dist/dist0:.4f}  separating value: relaxed point {gap:.5f}, best graph in pool {cur:.5f}',flush=True)
        CMIN=max(1e-9,float(np.abs(res).max())); starts=[pool[k] for k in np.argsort(-sol)[:6]] if len(sol) else pool; (v,g),n=climb(P,c,rnd.choice(starts),secs,rnd,T0=.02*max(abs(gap),1e-6))
        o=classes(P,g)
        if o and all(i in ix for i in o): z=np.zeros(len(K)); [z.__setitem__(ix[i],x) for i,x in o.items()]; F.append(z); pool.append(g)
        if it==rounds-1: print('steps per climb',n,'last best',v,'needed',gap)
    pickle.dump((K,R,m,res,[g.key() for g in pool],sol),open(f'hull_{mode}_{seed}.pkl','wb'))
