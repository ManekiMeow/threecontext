"""random walk on maximal triangle-free graphs with allowed pair types (bench.allowed): one event gets a prescribed degree class, the rest is repaired greedily.
usage: walk.py SECONDS SEED   writes graphs_walk_SEED.pkl {class (a<=b): list of 30x30 bool matrices that contain the class}"""
import os,sys; os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; import time
D=[(a,b) for a in range(1,10) for b in range(a,10) if a+b<=10 and b>1]
def bits(a): return [sum(1<<j for j in range(30) if a[i,j]) for i in range(30)]
def mat(N): return np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
def classes(A):
    s=set()
    for i in range(30):
        d=[int(A[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10]; s.add(tuple(sorted(d)))
    return s
def move(N,rnd,a,b,v):
    """event v gets a neighbours in one other context and b in the other one; edges between the new neighbours are removed; greedy completion"""
    N=N[:]; X=[c for c in range(3) if c!=v//10]; rnd.shuffle(X)
    def rem(i,j): N[i]&=~(1<<j); N[j]&=~(1<<i)
    def add(i,j): N[i]|=1<<j; N[j]|=1<<i
    old=[[y for y in range(10*c,10*c+10) if N[v]>>y&1] for c in X]; new=[]
    for o,k,c in zip(old,(a,b),X):
        o=o[:]; rnd.shuffle(o); r=[y for y in range(10*c,10*c+10) if y not in o]; rnd.shuffle(r); new.append((o+r)[:k])
    for o in old:
        for y in o: rem(v,y)
    Y,Z=new
    for y in Y:
        for z in Z:
            if N[y]>>z&1: rem(y,z)
    for y in Y+Z: add(v,y)
    # other events of the two contexts need a common neighbour with v
    for y in range(30):
        if y//10==v//10 or N[v]>>y&1 or N[v]&N[y]: continue
        c=Z if y//10==X[0] else Y; c=[u for u in c if not N[u]&N[y]]
        if a==1 or b==1 or not c: c=Z if y//10==X[0] else Y
        if not c: return None
        u=rnd.choice(c)
        for k in range(30):
            if N[u]>>k&1 and N[y]>>k&1:                          # remove the triangle u,y,k at the side of y (never an edge at v)
                if k!=v: rem(y,k)
        add(u,y)
    pairs=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]; rnd.shuffle(pairs)
    for i,j in pairs:
        if v in (i,j): continue
        if not N[i]>>j&1 and not N[i]&N[j]: add(i,j)
    for y in range(30):
        if y//10!=v//10 and not N[v]>>y&1 and not N[v]&N[y]: return None
    return N
def triangle(N): return any(N[i]>>j&1 and N[i]&N[j] for i in range(30) for j in range(i+1,30))
def main(T,seed):
    rnd=random.Random(seed); t=time.time(); out={d:[] for d in D}; tries=Counter(); pool=[]
    for f,k in [('graphs.txt',x) for x in rnd.sample(range(434),20)]+[('graphs2.txt',x) for x in rnd.sample(range(163),10)]:
        try: pool.append(bits(adjacency(k,file=f)))
        except AssertionError: pass
    why=Counter()
    while time.time()-t<T:
        d=min(D,key=lambda d:(len(out[d]),tries[d]*(1+rnd.random()))); tries[d]+=1; a,b=d if rnd.random()<.5 else d[::-1]; N=rnd.choice(pool); v=rnd.randrange(30)
        for _ in range(rnd.choice((0,0,1,2))):
            dd=rnd.choice(D); M_=move(N,rnd,*dd,rnd.randrange(30)); N=M_ if M_ else N
        M_=move(N,rnd,a,b,v)
        if M_ is None: why['none']+=1; continue
        assert not triangle(M_); A=mat(M_); deg=[[int(A[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10] for i in range(30)]
        if min(map(min,deg))<1: why['zero degree']+=1; continue
        if not allowed(A): why['types']+=1; continue
        s=classes(A); assert d in s
        for q in s:
            if len(out[q])<12: out[q].append(A)
        pool.append(M_); pool=pool[-60:]
    print({d:(len(v),tries[d]) for d,v in out.items()},dict(why)); return out
if __name__=='__main__':
    T,seed=float(sys.argv[1]),int(sys.argv[2]); out=main(T,seed); f='graphs_walk_%d.pkl'%seed; pickle.dump(out,open(f,'wb')); print('written',f)
