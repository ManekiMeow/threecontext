"""graphs with the facts of Lemma 2 that contain rare classes: an event with one neighbour in one context and two or three in the other.  usage: gen_special.py OUT.pkl SECONDS SEED"""
import sys,time,pickle,random; sys.argv,args=[sys.argv[0],'0','1'],sys.argv[1:]; exec(open('types_walk.py').read().split("start=[[")[0]); out,T,seed=args[0],float(args[1]),int(args[2]); rng=random.Random(seed); t0=time.time(); found={}; tries=0; W=Counter()
def complete(N,P):
    for i,j in P:
        if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
while time.time()-t0<T and min([W[c] for c in ((1,2),(2,1),(1,3),(3,1))]+[99])<3:
    # i = 0 in A, y in B its only neighbour there; y has 10-r neighbours in C, i the r others
    r=rng.choice((2,3)); o=rng.choice(((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0))); A,B,C=[list(range(10*c,10*c+10)) for c in o]; [rng.shuffle(z) for z in (A,B,C)]; i,y=A[0],B[0]; N=[0]*30; tries+=1
    def e(a,b): N[a]|=1<<b; N[b]|=1<<a
    e(i,y); [e(i,z) for z in C[:r]]; [e(y,z) for z in C[r:]]
    for a in A[1:1+rng.randrange(1,r+1)-0]:
        if pc(N[y]&MASK[A[0]//10])<r: e(y,a)
    ban={tuple(sorted((i,b))) for b in B[1:]}; P=[p for p in PAIRS if p not in ban]; w=[rng.random() for _ in range(30)]; P.sort(key=lambda p:rng.random()+rng.choice((0,.5,1))*(w[p[0]]+w[p[1]])); P0=[p for p in P if rng.random()<.5]
    complete(N,P); complete(N,PAIRS)
    for _ in range(40):                                                          # repair: random changes that do not touch the wanted star, kept if the number of violations does not grow
        if facts(N): break
        M2=list(N); Ed=[(a,b) for a,b in PAIRS if N[a]>>b&1 and i not in (a,b) and not (y in (a,b) and (a in C or b in C))]
        for a,b in rng.sample(Ed,rng.choice((1,2,3,5))): M2[a]^=1<<b; M2[b]^=1<<a
        Q=P[:]; rng.shuffle(Q); complete(M2,Q)
        f=lambda K:sum(max(0,2-pc(K[v]&MASK[c])) for v in range(30) for c in OTH[v//10])+sum(K[u]==K[v] for u in range(30) for v in range(u))
        if f(M2)<=f(N): N=M2
    if not facts(N): continue
    cl={tuple(pc(N[v]&MASK[c]) for c in OTH[v//10]) for v in range(30)}; new=[c for c in ((1,2),(2,1),(1,3),(3,1)) if c in cl]
    if not new: continue
    for c in new: W[c]+=1
    a=np.array([[bool(N[u]>>v&1) for v in range(30)] for u in range(30)]); found[len(found)]=a; pickle.dump(found,open(out,'wb')); print(new,types(N)<=S,'%.0fs'%(time.time()-t0),flush=True)
print('tries',tries,'found',len(found),dict(W))
