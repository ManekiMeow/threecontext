"""own generator of maximal triangle-free (10,10,10) graphs with a prescribed degree class (a,b) of one event; keeps graphs that bench.allowed accepts.
usage: gen.py SECONDS SEED   writes graphs_own.pkl {class: list of 30x30 bool matrices}"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; import time
def make(rnd,a,b):
    """event 0 (context 0) gets exactly a neighbours in context 1 and b in context 2, then greedy completion without further edges at 0; None if not maximal"""
    N=[0]*30; Y=rnd.sample(range(10,20),a); Z=rnd.sample(range(20,30),b)
    def add(i,j): N[i]|=1<<j; N[j]|=1<<i
    for y in Y+Z: add(0,y)
    pairs=[(i,j) for i in range(1,30) for j in range(i+1,30) if i//10!=j//10]; w=[rnd.random()**rnd.choice((1,2,3)) for _ in range(30)]; s=rnd.choice((0,.5,1,2)); rnd.shuffle(pairs); pairs.sort(key=lambda p:rnd.random()-s*(w[p[0]]+w[p[1]])*rnd.random())
    # events outside N(0) need a common neighbour with 0: give them one first
    pre=[]
    for v in range(10,30):
        if N[0]>>v&1: continue
        c=[y for y in (Z if v<20 else Y)]; rnd.shuffle(c); pre+=[(min(v,y),max(v,y)) for y in c[:1]]
    rnd.shuffle(pre)
    for i,j in pre+pairs:
        if not N[i]>>j&1 and not N[i]&N[j]: add(i,j)
    for v in range(10,30):
        if not N[0]>>v&1 and not N[0]&N[v]: return None
    return np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
def main(T,seed):
    rnd=random.Random(seed); t=time.time(); D=[(a,b) for a in range(1,10) for b in range(a,10) if a+b<=10 and b>1]; out={d:[] for d in D}; tries=Counter()
    while time.time()-t<T:
        d=min(D,key=lambda d:(len(out[d]),tries[d]+rnd.random())); tries[d]+=1; a,b=d if rnd.random()<.5 else d[::-1]; A=make(rnd,a,b)
        if A is None: continue
        deg=[[int(A[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10] for i in range(30)]
        if min(map(min,deg))<1: continue
        try: ok=allowed(A)
        except Exception as e: print('err',e); continue
        if ok: out[d].append(A)
    print({d:(len(v),tries[d]) for d,v in out.items()}); return out
if __name__=='__main__':
    T,seed=float(sys.argv[1]),int(sys.argv[2]); out=main(T,seed); f='graphs_own_%d.pkl'%seed; pickle.dump(out,open(f,'wb')); print('written',f)
