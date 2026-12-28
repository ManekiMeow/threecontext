"""Do the pair types of concrete graphs lie in my list?  Graphs: the stored ones (graphs.txt, graphs2.txt) and random maximal triangle-free graphs with a planted leaf.
Only graphs that satisfy the facts used (maximality, strict expansion for 2..8, |N(S)|>=|S| for 1 and 9, at most one leaf per context, no mutually single pair, no twins) are counted."""
import random,sys,time,collections,itertools; import mytypes as T
R10='/home/user/threecontext/search/minimality_work/round10/'
def stored(f):
    for line in open(R10+f).read().split('\n'):
        if line.strip(): r=[tuple(int(x,16) for x in w.split(',')) for w in line.split()]; yield [[r[i][c] for c in range(3)] for i in range(30)]       # N[i][c]: bit mask of the neighbours in context c
def maximal(N): 
    for i in range(30):
        for j in range(i+1,30):
            a,b=i//10,j//10
            if a==b: 
                if N[i][a]: return False
                continue
            c=3-a-b; edge=N[i][b]>>(j%10)&1
            if edge!=(N[j][a]>>(i%10)&1) or bool(N[i][c]&N[j][c])==bool(edge): return False       # adjacent: no common neighbour; not adjacent: at least one
    return True
def facts(N):
    if not maximal(N): return False
    for a in range(3):
        for b in range(3):
            if a==b: continue
            U=[0]*1024
            for S in range(1,1024):
                low=S&-S; U[S]=U[S^low]|N[10*a+low.bit_length()-1][b]; s=bin(S).count('1')
                if bin(U[S]).count('1')<s+(2<=s<=8): return False
        L=[i for i in range(10*a,10*a+10) if any(bin(N[i][b]).count('1')==1 for b in range(3) if b!=a)]
        if len(L)>1: return False
        if len({tuple(N[i]) for i in range(10*a,10*a+10)})<10: return False
    for i in range(30):
        for b in range(3):
            if b!=i//10 and bin(N[i][b]).count('1')==1: j=10*b+N[i][b].bit_length()-1
            else: continue
            if bin(N[j][i//10]).count('1')==1: return False
    return True
def types(N):
    out=set(); pc=lambda x:bin(x).count('1')
    for p in itertools.permutations(range(3)):
        for i in range(10*p[0],10*p[0]+10):
            for h in (0,1):
                for j in range(10*p[h],10*p[h]+10):
                    if i==j: continue
                    n=[]
                    for c in p:
                        x,y=N[i][c],N[j][c]
                        if j//10==c: x&=~(1<<j%10)
                        if i//10==c: y&=~(1<<i%10)
                        n.append((pc(x&~y),pc(y&~x),pc(x&y)))
                    out.add(((0,h),((0,1),) if N[i][j//10]>>(j%10)&1 else (),tuple(n)))
    return out
def grow(R,leaf):
    """random greedy maximal triangle-free tripartite graph; with leaf: event 0 has the single neighbour 10 in context 1 and b neighbours in context 2, event 10 the others"""
    N=[[0]*3 for _ in range(30)]; no=set()
    def add(i,j): N[i][j//10]|=1<<j%10; N[j][i//10]|=1<<i%10
    if leaf:
        b=R.randint(3,9); add(0,10); Z=R.sample(range(20,30),b)
        for z in range(20,30): add(0 if z in Z else 10,z)
        no={(0,j) for j in range(11,20)}
    P=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10 and (i,j) not in no]; R.shuffle(P)
    if R.random()<.7: q=R.random()*2; P.sort(key=lambda e:R.random()*(1+q*(e[0]//10+e[1]//10==1)))
    for i,j in P:
        c=3-i//10-j//10
        if not N[i][c]&N[j][c]: add(i,j)
    return N
t=time.time(); tot=collections.Counter(); seen={'leaf':set(),'noleaf':set()}
def use(N,src):
    if not facts(N): tot[src,'facts fail']+=1; return
    case='leaf' if any(bin(N[i][b]).count('1')==1 for i in range(30) for b in range(3) if b!=i//10) else 'noleaf'; k=types(N); bad=[x for x in k if not T.occurs(x,case)]; tot[src,case]+=1; seen[case]|=k; assert not bad,(src,case,bad[:3])
for f in ('graphs.txt','graphs2.txt'):
    for N in stored(f): use(N,f)
R=random.Random(11)
while time.time()-t<float(sys.argv[1]): use(grow(R,R.random()<.8),'random')
print(dict(tot),'%.0fs'%(time.time()-t)); print('types met (names)',{c:len(S) for c,S in seen.items()},'all in the list')
