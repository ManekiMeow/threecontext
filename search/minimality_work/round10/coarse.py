"""Coarse common-neighbour statistics of a relaxed point against genuine triangle-free graphs."""
import sys; from cg import *; from scipy.optimize import nnls
SAME=[(a,b) for a in range(6) for b in range(a,6)]; NON=list(range(7)); CO={('s',)+q:i for i,q in enumerate(SAME)}; CO.update({('n',q):len(SAME)+i for i,q in enumerate(NON)}); NC=len(CO); EDGE=NC
def cat(k):
    n=k[2]
    if k[0]==(0,0): a=tuple(sorted((min(n[1][2],5),min(n[2][2],5)))); return CO[('s',)+a]
    return EDGE if k[1] else CO['n',min(n[2][2],6)]
def coarse_graph(g):
    """probabilities over unordered same-context pairs and cross pairs; last entry: edge density"""
    v=np.zeros(NC+1); n=g.n; bc=int.bit_count
    for X in range(3):
        B,C=[x for x in range(3) if x!=X]
        for i in range(10*X,10*X+10):
            for j in range(i+1,10*X+10): a,b=bc(n[i][B]&n[j][B]),bc(n[i][C]&n[j][C]); v[CO[('s',)+tuple(sorted((min(a,5),min(b,5))))]]+=1/135
        for Y in range(X+1,3):
            Z=3-X-Y
            for i in range(10*X,10*X+10):
                for j in range(10*Y,10*Y+10):
                    if n[i][Y]>>(j-10*Y)&1: v[EDGE]+=1/300
                    else: v[CO['n',min(6,bc(n[i][Z]&n[j][Z]))]]+=1/300
    return v
def types(g): 
    from collections import Counter
    return Counter(tuple(sorted(x.bit_count() for y,x in enumerate(g.n[v]) if y!=v//10)) for v in range(30))
def anneal(f,g,secs,rnd,T0,P=None):
    s=f(g); best=(s,g); t0=time.time(); n=0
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
        h.complete(rnd); v=f(h)
        if v>=s or rnd.random()<np.exp((v-s)/T): g,s=h,v
        if s>best[0]: best=(s,g)
    return best,n
def coarse_point(d,r):
    v=np.zeros(NC+1)
    for k,(c,a,b) in d['pairs'].items():
        if c:
            (i,z),=c.items()
            if i in r: v[cat(k)]+=r[i]*z
    return v
if __name__=='__main__':
    from hull import target_leaf,target_full
    seed=int(sys.argv[2]); rnd=random.Random(seed); names={v:k for k,v in CO.items()}; names[EDGE]='edge'
    if sys.argv[1]=='escape': d,r=target_leaf(S+'single/cert_escape.npz','none',{(3,4):9,(3,3):10,(2,5):5,(2,4):5,(2,6):1})
    else: d,r=target_full(S+f'runs/d19_{sys.argv[1]}.npz',sys.argv[1])
    R=coarse_point(d,r); D=1/np.sqrt(R+.004); pool=[Gr([set(x) for x in g[5]]) for g in json.load(open('good.json'))]; F=[coarse_graph(g) for g in pool]; t0=time.time(); secs=float(sys.argv[4])
    for it in range(int(sys.argv[3])):
        A=np.array(F).T*D[:,None]; sol,_=nnls(np.vstack([A,1e3*np.ones(len(F))]),np.append(D*R,1e3)); m=np.array(F).T@sol; c=D*D*(R-m); dist=np.sqrt(((D*(R-m))**2).sum()); need=c@R; cur=max(v@c for v in F)
        (v,g),n=anneal(lambda h:float(coarse_graph(h)@c),pool[int(np.argmax(np.array(F)@c))] if rnd.random()<.7 else rnd.choice(pool),secs,rnd,.05*abs(need-cur)+1e-4)
        if it%3==0: print(f'round {it} {time.time()-t0:.0f}s distance {dist:.4f} functional: relaxed {need:.4f}, best known graph {cur:.4f}, new graph {v:.4f} ({n} steps)',flush=True)
        pool.append(g); F.append(coarse_graph(g))
    print('category: relaxed / nearest mixture of graphs / coefficient of the separating functional')
    for i in np.argsort(-np.abs(R-m)*D)[:14]: print('  ',names[i],round(R[i],4),round(m[i],4),round(c[i],2))
    pickle.dump((R,m,c,need,cur,[g.key() for g in pool]),open(f'coarse_{sys.argv[1]}_{seed}.pkl','wb'))
