"""Attack on the theorem: largest margin t*(E) over maximal triangle-free graphs E of sizes (10,10,11) with all degrees in 3..5
(mode T), or search for realizations with interior of other sizes starting from H33 with split events (mode S)."""
import sys,time,json,glob,numpy as np
sys.path.insert(0,'.'); from ipm import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); mode=sys.argv[3]; rng=np.random.default_rng(seed); t0=time.time()
def h33adj():
    pts=[(x,y) for x in range(3) for y in range(3)]; L=[]
    for cls,(a,b) in enumerate(((1,0),(0,1),(1,1),(1,2))):
        for c in range(3): L.append((cls,frozenset(i for i,(x,y) in enumerate(pts) if (a*x+b*y)%3==c)))
    A=np.zeros((33,33),bool)
    e=[np.array([np.cos(2*np.pi*k/3),np.sin(2*np.pi*k/3)]) for k in range(3)]; tet=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    V=[]
    for a in range(9):
        u=-np.ones(9)/9; u[a]+=1; v=np.zeros(22); v[0]=1/3; v[1:19]=np.kron(u,e[0]); V.append(v)
    for k in (1,2):
        for cls,S in L:
            h=-np.ones(9)/3; h[list(S)]+=1; v=np.zeros(22); v[0]=1/np.sqrt(12); v[1:19]=-np.kron(h,e[k])/np.sqrt(3); v[19:]=tet[cls]/2; V.append(v)
    V=np.array(V); G=V@V.T; return (abs(G)>1e-9)&~np.eye(33,dtype=bool)
def ctxof(sizes): return np.repeat(range(3),sizes)
def blow(adj,sizes,i):
    """split event i into two with equal lists"""
    n=len(adj); order=list(range(i+1))+[i]+list(range(i+1,n)); A=adj[np.ix_(order,order)].copy(); c=ctxof(sizes)[i]; s=list(sizes); s[c]+=1; return A,tuple(s)
def complete(A,ctx,hi):
    n=len(A); pairs=[(i,j) for i in range(n) for j in range(i+1,n) if ctx[i]!=ctx[j] and not A[i,j]]; rng.shuffle(pairs)
    for i,j in pairs:
        if (A[i]&A[j]).any(): continue
        if hi and (A[i][ctx==ctx[j]].sum()>=hi or A[j][ctx==ctx[i]].sum()>=hi): continue
        A[i,j]=A[j,i]=True
    return A
def degs(A,ctx): return np.array([[A[i][ctx==y].sum() for y in range(3) if y!=ctx[i]] for i in range(len(A))])
def maximal(A,ctx):
    C=(A.astype(int)@A.astype(int))>0; X=ctx[:,None]!=ctx[None,:]; return not (X&~A&~C).any()
def step(A,ctx,hi,k):
    B=A.copy(); I,J=np.nonzero(np.triu(B))
    for e in rng.integers(len(I),size=k): B[I[e],J[e]]=B[J[e],I[e]]=False
    return complete(B,ctx,hi)
def anneal(A,sizes,lo,hi,needmax,Tend,temp,stallmax,tol=2e-5,goal=None):
    ctx=ctxof(sizes); v=full_red(sizes,A).margin(tol)[0]; best=(v,A.copy()); n=0; stall=0; tries=0
    while time.time()<Tend and stall<stallmax:
        B=step(A,ctx,hi,rng.integers(1,4)); tries+=1
        if (B==A).all() or degs(B,ctx).min()<lo or (needmax and not maximal(B,ctx)): continue
        w=full_red(sizes,B).margin(tol)[0]; n+=1
        if w>v or rng.random()<np.exp((w-v)/temp):
            if w>v+1e-6: stall=0
            A,v=B,w
        else: stall+=1
        temp=max(temp*.985,2e-5)
        if v>best[0]: best=(v,A.copy())
        if goal and v>goal: break
    return best,n,tries
masks=lambda A:[int(sum(1<<int(j) for j in np.nonzero(r)[0])) for r in A]
if mode=='T':
    import os
    base='../rows/base/'
    Gs=json.load(open(base+'cov.json')); Gs=[g for g in Gs if len(g)==31]; sizes=(10,10,11); ctx=ctxof(sizes); start=[]
    for g in Gs:
        A=np.array([[bool(m>>j&1) for j in range(31)] for m in g]); start.append(A)
    A=start[0]; print('graphs',len(start),'check symmetric',all((A==A.T).all() for A in start),'maximal',all(maximal(A,ctx) for A in start),'degrees',min(degs(A,ctx).min() for A in start),max(degs(A,ctx).max() for A in start))
    vals=[]; t1=time.time()
    for A in start:
        if time.time()-t1>25: break
        vals.append(full_red(sizes,A).margin(2e-5)[0])
    print('margins of the stored graphs:',len(vals),'max',round(max(vals),5),'min',round(min(vals),5),flush=True)
    order=np.argsort(vals)[::-1]; res=[]
    for r in order:
        if time.time()-t0>T: break
        b,n,tr=anneal(start[r],sizes,3,5,True,t0+T,0.0006,60); res.append((round(b[0],6),n,tr)); 
        if b[0]==max([b[0]]+[x[0] for x in res]): keep=b
    print('annealed',res); print('best',keep[0],masks(keep[1]))
else:
    extra=[int(x) for x in sys.argv[4].split(',')]   # events of H33 to split (indices in the current numbering, descending)
    A=h33adj(); sizes=(9,12,12); print('H33 margin',full_red(sizes,A).margin(1e-7)[:2])
    for i in extra: A,sizes=blow(A,sizes,i)
    ctx=ctxof(sizes); A=complete(A,ctx,0); print(sizes,'split margin',full_red(sizes,A).margin(1e-6)[:2],flush=True)
    b,n,tr=anneal(A,sizes,1,0,True,t0+T,0.0004,100000); print('best margin',b[0],'evaluations',n,'tries',tr,'degrees',degs(b[1],ctx).min(0),degs(b[1],ctx).max(0)); print(masks(b[1]))
