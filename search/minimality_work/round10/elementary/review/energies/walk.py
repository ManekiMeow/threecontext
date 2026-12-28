"""random walk on maximal triangle-free (10,10,10) graphs whose pair types all belong to the model; keeps the graphs that bring new pair types.
usage: walk.py OUT.npz SECONDS SEED"""
import time,sys; t0=time.time(); from lines import *
out,T,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); rnd=random.Random(seed); names=pickle.load(open(ROWS+'names.pkl','rb')); reps=names['reps']
def orbit(t):
    c,e,n=t; sw=lambda z:(z[1],z[0],z[2]); S=(c,e,tuple(map(sw,n))) if c[1]==0 else (c,e,(sw(n[1]),sw(n[0]),sw(n[2])))
    L=[t,S]; return L+[(c,e,(q[0],q[2],q[1])) for c,e,q in L] if c[1]==0 else L
ALL={}
for r in reps:
    for t in orbit(r): ALL[t]=r
mask=[((1<<10)-1)<<(10*c) for c in range(3)]; pc=int.bit_count; pairs=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]
def complete(N,order):
    for i,j in order:
        if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
def typ(N):
    """types of all ordered pairs (one naming of the contexts for each orbit) or None if one is not in the model"""
    s=set(); D=[[pc(N[i]&m) for m in mask] for i in range(30)]
    for i in range(30):
        for c in range(3):
            if c!=i//10 and not D[i][c]: return None
        if sum(D[i])>10: return None
    for i in range(30):
        for j in range(i+1,30):
            A,B=i//10,j//10; x,y=N[i]&~(1<<j),N[j]&~(1<<i); o,b=x&~y,y&~x; k=x&y; cs=(A,*[z for z in range(3) if z!=A]) if A==B else (A,B,3-A-B)
            t=((0,0) if A==B else (0,1),((0,1),) if N[i]>>j&1 else (),tuple((pc(o&mask[c]),pc(b&mask[c]),pc(k&mask[c])) for c in cs)); r=ALL.get(t)
            if r is None: return None
            s.add(r)
    return s
def connected(N):
    for A in range(3):
        for B in range(A):
            m=mask[A]|mask[B]; s=1<<(10*A); w=[10*A]
            while w:
                v=w.pop(); n=N[v]&m&~s; s|=n
                while n: l=n&-n; w.append(l.bit_length()-1); n^=l
            if s!=m: return False
    return True
start=[]
for f,n in (('graphs.txt',434),('graphs2.txt',163)):
    for k in rnd.sample(range(n),25):
        try: a=adjacency(k,file=f); start.append([sum(1<<j for j in range(30) if a[i,j]) for i in range(30)])
        except AssertionError: pass
for z in ('ga.npz','gb.npz'):
    if os.path.exists(z): start+=[[sum(1<<j for j in range(30) if a[i,j]) for i in range(30)] for a in np.load(z)['a']]
seen=set(); keep=[]; pool=[]; tried=acc=0
for N in start:
    s=typ(N)
    if s: pool.append((N,s)); 
while time.time()-t0<T:
    N,_=pool[rnd.randrange(len(pool))] if rnd.random()<.5 else pool[-1-rnd.randrange(min(12,len(pool)))]; steps=rnd.choice((1,1,2,4))
    for _ in range(steps):
        tried+=1; K=N[:]; mode=rnd.random(); ban=set()
        if mode<.35:                                  # an event loses most of its neighbours in one context
            i=rnd.randrange(30); c=rnd.choice([c for c in range(3) if c!=i//10]); L=[j for j in range(10*c,10*c+10) if K[i]>>j&1]; rnd.shuffle(L); q=rnd.choice((1,2,2,3))
            for j in L[q:]: K[i]&=~(1<<j); K[j]&=~(1<<i); ban.add((min(i,j),max(i,j)))
        elif mode<.6:                                 # an event gains neighbours in a context
            i=rnd.randrange(30); c=rnd.choice([c for c in range(3) if c!=i//10]); 
            for j in rnd.sample(range(10*c,10*c+10),rnd.choice((1,2,3))):
                if K[i]>>j&1: continue
                cm=K[i]&K[j]
                while cm: l=cm&-cm; k=l.bit_length()-1; cm^=l; e=(i,k) if rnd.random()<.5 else (j,k); K[e[0]]&=~(1<<k); K[k]&=~(1<<e[0])
                K[i]|=1<<j; K[j]|=1<<i
        else:
            E=[(i,j) for i,j in pairs if K[i]>>j&1]
            for i,j in rnd.sample(E,rnd.choice((1,2,3,5,8,14))): K[i]&=~(1<<j); K[j]&=~(1<<i)
        o=pairs[:]; rnd.shuffle(o); complete(K,[p for p in o if p not in ban]+[p for p in o if p in ban]); s=typ(K)
        if s is None or not connected(K): continue
        acc+=1; N=K; new=s-seen
        if new: seen|=new; pool.append((K,s)); keep.append((len(new),K))
a=np.array([[[bool(K[i]>>j&1) for j in range(30)] for i in range(30)] for _,K in keep]); assert all(allowed(x) for x in a[::max(1,len(a)//20)]); np.savez_compressed(out,a=a)
print(out,'moves',tried,'accepted',acc,'kept',len(keep),'types',len(seen),'of',len(reps),'same context',sum(r[0][1]==0 for r in seen),'edges',sum(bool(r[1]) for r in seen),'%.0fs'%(time.time()-t0))
