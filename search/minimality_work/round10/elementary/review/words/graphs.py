"""Own generator of maximal triangle-free (10,10,10) graphs with a prescribed edge class: root i in A with degrees d=(d_B,d_C), partner j in B with degrees h=(h_A,h_C), i~j.
The remaining edges are added in random order; then everything is rejected that the model excludes (twins, two leaves in a context, two adjacent leaves, degree sum above 10, disconnected pair graphs).
usage: graphs.py SECONDS SEED   collects graphs until every edge class of the model occurs, writes pool_SEED.pkl"""
import random,sys,time,pickle
pc=lambda x:bin(x).count('1'); MASK=[1023<<10*c for c in range(3)]; PAIRS=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]
def complete(rnd,d=None,h=None,skew=0.):
    N=[0]*30; fixed=()
    def add(i,j): N[i]|=1<<j; N[j]|=1<<i
    if d:
        A,B,C=[list(range(10*c,10*c+10)) for c in range(3)]; i,j=0,10
        if d[1]+h[1]>10: return None
        nb=[j]+rnd.sample(B[1:],d[0]-1); na=[i]+rnd.sample(A[1:],h[0]-1); c=rnd.sample(C,d[1]+h[1]); nc,mc=c[:d[1]],c[d[1]:]
        for y in nb+nc: add(i,y)
        for y in na+mc:
            if not N[j]>>y&1: add(j,y)
        fixed=(i,j)
        for a in range(30):
            for b in range(a):
                if N[a]>>b&1 and N[a]&N[b]: return None
    P=PAIRS[:]; w=[rnd.random() for _ in range(30)]; P.sort(key=lambda q:rnd.random()-skew*(w[q[0]]+w[q[1]])*rnd.random())
    for a,b in P:
        if a in fixed or b in fixed: continue
        if not N[a]>>b&1 and not N[a]&N[b]: add(a,b)
    for x in fixed:                                  # maximal also at the planted events
        for y in range(30):
            if y//10!=x//10 and not N[x]>>y&1 and not N[x]&N[y]: return None
    return N
def good(N):
    deg=[[pc(N[i]&MASK[c]) for c in range(3) if c!=i//10] for i in range(30)]
    if min(map(min,deg))<1 or max(map(sum,deg))>10 or min(map(max,deg))<2: return False
    for c in range(3):
        if sum(min(deg[i])==1 for i in range(10*c,10*c+10))>1: return False
        for b in range(3):
            if b!=c and len({N[i]&MASK[b] for i in range(10*c,10*c+10)})<10: return False
        for i in range(10*c,10*c+10):
            for j in range(10*c,i):
                n=[(pc(N[i]&~N[j]&MASK[b]),pc(N[j]&~N[i]&MASK[b]),pc(N[i]&N[j]&MASK[b])) for b in range(3) if b!=c]
                for x,z in (n,n[::-1]):
                    if bool(x[0])!=bool(z[1]) or bool(x[1])!=bool(z[0]) or sum(x)<2 or z[2]>10-sum(x): return False
                if not (n[0][0]*n[1][1] or n[0][1]*n[1][0]): return False
    for i,j in PAIRS:
        a,b=i//10,j//10; c=3-a-b; da=pc(N[i]&MASK[b]); db=pc(N[j]&MASK[a])
        if N[i]>>j&1:
            if da==db==1: return False
        else:
            m=pc(N[i]&N[j]&MASK[c])
            if not m or m>10-max(da,db): return False
    for a in range(3):
        for b in range(a):
            seen=1<<10*a; new=seen
            while new:
                x=0
                while new: l=new&-new; x|=N[l.bit_length()-1]; new^=l
                new=x&(MASK[a]|MASK[b])&~seen; seen|=new
            if pc(seen)<20: return False
    return True
def classes(N):
    """edge classes (d,h), d<=h, of the graph"""
    s=set()
    for i in range(30):
        for j in range(30):
            if N[i]>>j&1:
                a,b=i//10,j//10; c=3-a-b; d=(pc(N[i]&MASK[b]),pc(N[i]&MASK[c])); h=(pc(N[j]&MASK[a]),pc(N[j]&MASK[c]))
                if d<=h: s.add((d,h))
    return s
def matrix(N):
    import numpy as np
    return np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
_pool=None
def planted(seed,reps):
    global _pool
    if _pool is None: _pool=pickle.load(open('/tmp/claude-0/s/787916103361/scratchpad/review/words/pool.pkl','rb'))
    return matrix(_pool[seed]) if seed<len(_pool) else None
if __name__=='__main__':
    T,seed=float(sys.argv[1]),int(sys.argv[2]); t=time.time(); rnd=random.Random(seed); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
    D=sorted((a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1); want=pickle.load(open('/tmp/claude-0/s/787916103361/scratchpad/review/words/want.pkl','rb')); cov=set(); pool=[]; tries=0; todo=sorted(want); fails={}
    while time.time()-t<T:
        todo=[q for q in todo if q not in cov]
        if not todo: break
        q=min(todo,key=lambda q:(fails.get(q,0),rnd.random())); fails[q]=fails.get(q,0)+1
        for _ in range(40):
            tries+=1; N=complete(rnd,*q,skew=rnd.choice((0,0,.5,1,2)))
            if N and good(N): c=classes(N); new=(c&want)-cov; cov|=c; pool.append((len(new),N)) if new else None; break
    print('tries',tries,'graphs kept',len(pool),'edge classes',len(cov&want),'of',len(want),'missing',len(todo),'%.0fs'%(time.time()-t)); pickle.dump(([N for _,N in pool],cov),open('/tmp/claude-0/s/787916103361/scratchpad/review/words/pool_%d.pkl'%seed,'wb'))
