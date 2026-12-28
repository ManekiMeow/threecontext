"""Synthetic maximal triangle-free graphs with an event i=0 of the class (1,2): all pairs that contain an event of this class must have a type of the model (the other pairs may not).
usage: gen12.py SECONDS SEED"""
from own import *; import time
rng=random.Random(int(sys.argv[2])); T0=time.time(); M=Model(); reps=M.reps
def orient(k):
    c,e,n=k; out=set(); m=lambda z:(z[1],z[0],z[2])
    for fl in (0,1):
        for ex in ((0,1) if c[1]==0 else (0,)):
            q=n
            if c[1]==0:
                if fl: q=tuple(m(z) for z in q)
                if ex: q=(q[0],q[2],q[1])
            elif fl: q=(m(q[1]),m(q[0]),m(q[2]))
            out.add((c,e,tuple(q)))
    return out
S=set(); [S.update(orient(k)) for k in reps]; print('oriented types',len(S))
def rowtypes(N,i):
    """types of all (order,i,j)"""
    out=[]
    for X,Y,Z in permutations(range(3)):
        if i//10!=X: continue
        for kind,W in ((0,X),(1,Y)):
            for j in range(10*W,10*W+10):
                if j==i: continue
                cnt=[]
                for c in (X,Y,Z):
                    m=(1023<<(10*c))&~(1<<i)&~(1<<j); a,b=N[i]&m,N[j]&m; cnt.append((bin(a&~b).count('1'),bin(b&~a).count('1'),bin(a&b).count('1')))
                out.append(((0,kind),((0,1),) if N[i]>>j&1 else (),tuple(cnt)))
    return out
pc=lambda v:bin(v).count('1'); best=99; found=[]
PAIRS=[(a,b) for a in range(30) for b in range(a+1,30) if a//10!=b//10]
def cls(N,i): return tuple(sorted(pc(N[i]>>(10*c)&1023) for c in range(3) if c!=i//10))
def complete(N,P,ban):
    for a,b in P:
        if (a,b) in ban or N[a]>>b&1 or N[a]&N[b]: continue
        N[a]|=1<<b; N[b]|=1<<a
def bad(N): return sum(t not in S for i in range(30) if cls(N,i)==(1,2) for t in rowtypes(N,i))
while time.time()-T0<float(sys.argv[1]) and len(found)<3:
    N=[0]*30
    def e(a,b): N[a]|=1<<b; N[b]|=1<<a
    e(0,10); e(0,20); e(0,21); [e(10,c) for c in range(22,30)]; e(10,1)
    B=list(range(11,20)); rng.shuffle(B); k=rng.choice((3,4,4,5,5)); [e(20,b) for b in B[:k]]; [e(21,b) for b in B[k:]]          # every other event of B needs a common neighbour with 0
    ban={(0,b) for b in range(11,20)}|{(0,c) for c in range(22,30)}|{(a,10) for a in range(2,10)}
    P=PAIRS[:]; w=[rng.random() for _ in range(30)]; P.sort(key=lambda p:rng.random()+.7*(w[p[0]]+w[p[1]])); complete(N,P,ban); cur=bad(N)
    for _ in range(400):
        if cur==0 or time.time()-T0>float(sys.argv[1]): break
        M2=list(N); Ed=[(a,b) for a,b in PAIRS if N[a]>>b&1 and 0 not in (a,b) and 10 not in (a,b)]
        for a,b in rng.sample(Ed,rng.choice((1,1,2,3))): M2[a]^=1<<b; M2[b]^=1<<a
        rng.shuffle(P); complete(M2,P,ban); c=bad(M2)
        if c<=cur: N,cur=M2,c
    if cur<=best: best=cur; print('best',best,'%.0fs'%(time.time()-T0),[(i,cls(N,i),t) for i in range(30) if cls(N,i)==(1,2) for t in rowtypes(N,i) if t not in S],{v:cls(N,v) for v in (0,1,10,20,21)},flush=True)
    if cur==0 and cls(N,0)==(1,2):
        a=np.array([[bool(N[u]>>v&1) for v in range(30)] for u in range(30)]); assert (a==a.T).all(); found.append(a); print('found',dict(classes_of(a)),'%.0fs'%(time.time()-T0),flush=True)
np.savez_compressed('g12_%s.npz'%sys.argv[2],a=np.array(found)); print('graphs',len(found))
