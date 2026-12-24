"""Checks of RK2-DEG+ (combinatorial part).  (1) random connected A-X supports with all degrees <= 3 (sampling, a test of the
lemma, not an enumeration): lower bound LB = (3/4)(1 - def_c) at random and at extreme deficits; whenever def >= 2/9 the
structure must be the (j,i) = (4,6) one.  (2) planted exceptional structures (Fano minus a line; Pasch + three pair blocks),
exact LP value of max sum W.  (3) certificates V of cases (alpha), (beta): norm and bound."""
import itertools, numpy as np
from scipy.optimize import linprog
rng=np.random.default_rng(7)
def dgraph(blocks):
    B=np.zeros((10,10),int)
    for b in blocks:
        for u,v in itertools.combinations(b,2): B[u,v]+=1; B[v,u]+=1
    D=(B==0); np.fill_diagonal(D,False); return D
def connected(blocks):
    comp=list(range(10))
    def f(x):
        while comp[x]!=x: x=comp[x]
        return x
    for b in blocks:
        for u in b[1:]: comp[f(u)]=f(b[0])
    return len({f(i) for i in range(10)})==1
def deficiency(D,c):
    best=(0.,())
    N=[sum(1<<b for b in range(10) if D[a,b]) for a in range(10)]
    m=np.array([sum(c[b] for b in range(10) if s>>b&1) for s in range(1024)])
    for s in range(1,1024):
        nb=0
        for a in range(10):
            if s>>a&1: nb|=N[a]
        if nb&s: continue
        v=m[s]-m[nb]
        if v>best[0]+1e-15: best=(v,(bin(nb).count('1'),bin(s).count('1')))
    return best
def lp(D,c):
    E=[(a,b) for a in range(10) for b in range(a+1,10) if D[a,b]]
    A=np.zeros((10,len(E)))
    for k,(a,b) in enumerate(E): A[a,k]=A[b,k]=1
    r=linprog(-2*np.ones(len(E)),A_ub=A,b_ub=c); return -r.fun
def rand_support(nx):
    for _ in range(100000):
        cap=[3]*10; blocks=[]
        stubs=np.repeat(np.arange(10),3); rng.shuffle(stubs); cuts=[list(stubs[3*i:3*i+3]) for i in range(10)]
        extra=nx-10
        bl=[sorted(set(int(v) for v in b)) for b in cuts]
        for _e in range(extra):
            i=int(rng.integers(len(bl)))
            if len(bl[i])>1: k=int(rng.integers(1,len(bl[i]))); bl.append(bl[i][:k]); bl[i]=bl[i][k:]
        if len(bl)==nx and all(bl) and set(sum(bl,[]))==set(range(10)) and connected(bl): return bl
seen={}; worst=9; lperr=0; n=0
for trial in range(700):
    nx=int(rng.choice([10,11,12])); bl=rand_support(nx); D=dgraph(bl)
    assert D.sum(1).min()>=3
    cs=[1/9-rng.dirichlet(np.ones(10)*rng.choice([.1,1,10]))/9]
    v=int(rng.integers(10)); d=np.full(10,1e-9); d[v]=1/9-9e-9; cs.append(1/9-d)
    for c in cs:
        dv,ji=deficiency(D,c); n+=1
        if dv>=2/9: seen[ji]=seen.get(ji,0)+1
        if trial<60: lperr=max(lperr,abs(lp(D,c)-(1-dv)))
        if ji!=(4,6) : worst=min(worst,.75*(1-dv))
print("random supports: %d (support, c) cases; def>=2/9 occurs only for (j,i) in"%n,seen,"; min bound otherwise %.4f (7/12=%.4f); LP duality err %.1e"%(worst,7/12,lperr))
# planted: T={0..5}, S={6..9}; Pasch on T with pairs {0,1},{2,3},{4,5}
pasch=[[0,2,4],[0,3,5],[1,2,5],[1,3,4]]
for nm,pairs,rest in (("alpha",[[0,1,6],[2,3,7],[4,5,8]],[[6,7,9],[8,9],[7,8,9]]),("beta",[[0,1,6],[2,3,6],[4,5,7]],[[6,8,9],[7,8,9],[8,9,7]]),("alpha, one s missing",[[0,1,6],[2,3,7],[4,5]],[[6,7,8],[8,9],[6,8,9]])):
    bl=pasch+pairs+rest; D=dgraph(bl); deg=[sum(a in b for b in bl) for a in range(10)]
    vals=[]
    for v in range(10):
        d=np.full(10,1e-9); d[v]=1/9-9e-9; vals.append(deficiency(D,1/9-d)[0])
    print(nm,"connected",connected(bl),"max A-degree",max(deg),"min_v (3/4)(1-def) = %.4f"%(.75*(1-max(vals))))
    V=np.zeros((10,10))
    def put(s,ts,w):
        for t in ts: V[s,t]=V[t,s]=w
    if nm.startswith("alpha"):
        x=np.sqrt(3/32); y=2*x/3; put(6,[2,3,4,5],x); put(7,[0,1,4,5],x); put(8,[0,1,2,3],x); put(9,range(6),y)
    else: put(6,[4,5],.58); put(7,[0,1,2,3],.3); put(8,range(6),.2); put(9,range(6),.2)
    assert not (V[~D]!=0).any()
    print("   V: supported on D_X, norm %.6f, bound min_v (sum V - 2 r_v)/12 = %.5f"%(np.linalg.norm(V,2),(V.sum()-2*V.sum(1)).min()/12))
