"""The four pair types (0,0,0),(a,b,0),(b,a,0) with a+b=10 that t_plant cannot plant, because the graph between Y and Z falls into two components: use p=1/10 in Y and Z, so that the row sums can be solved.
Also: the five types with counts ((0,9,0),(k,0,0),(0,0,1)) contain two mutual leaves and cannot occur."""
import t_plant as T; from t_plant import *
def gram2(a,rng):
    p=np.full(30,.1); q=1+.05*rng.normal(size=10); p[:10]=q/q.sum(); C=[list(range(10*c,10*c+10)) for c in range(3)]; F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(C[A],C[B])]); n=len(I); M=np.zeros((20,n)); M[I,range(n)]=1; M[10+J,range(n)]=1; b=np.concatenate([p[C[A]],p[C[B]]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n); x=x+np.linalg.lstsq(M,b-M@x,rcond=None)[0]
            if abs(M@x-b).max()>1e-11: return None
            for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return C,F
def plant2(ty,rng):
    n=ty[2]; N=[0]*30
    def E(a,b): N[a]|=1<<b; N[b]|=1<<a
    for c in (1,2):
        ev=list(range(10*c,10*c+10)); rng.shuffle(ev)
        for y in ev[:n[c][0]]: E(0,y)
        for y in ev[n[c][0]:]: E(1,y)
    P=[(a,b) for a in range(2,30) for b in range(a+1,30) if a//10!=b//10]; rng.shuffle(P)
    for a,b in P:
        if not N[a]>>b&1 and not N[a]&N[b]: E(a,b)
    return np.array([[bool(N[u]>>v&1) for v in range(30)] for u in range(30)])
M=Model(); L=index(M); R=Report(); rng=random.Random(3)
for a in (2,3,4,5):
    ty=((0,0),(),((0,0,0),(a,10-a,0),(10-a,a,0))); name=T.CAN[ty]
    for k in range(3000):
        A=plant2(ty,rng); g=gram2(A,np.random.default_rng(k)) if min(A[i,10*c:10*c+10].sum() for i in range(30) for c in range(3) if c!=i//10) else None
        if g: break
    else: print('no graph',a); continue
    T.gram=lambda A,r,g=g:g; one(M,L,name,A,R,0); print('type',a,10-a,'done after',k+1,'graphs, degrees of i and j',(a,10-a),(10-a,a))
R.show()
for k in range(1,9):
    ty=((0,1),(),((0,9,0),(k,0,0),(0,0,1)))
    if ty in T.CAN: print('type',ty[2],'in the model; its common neighbour z has only i as neighbour in X, and i has only z in Z: mutual leaves')
