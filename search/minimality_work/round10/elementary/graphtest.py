"""Test of the list of pair types on random graphs: every maximal triangle-free (10,10,10) graph with strict expansion, distinct neighbourhoods, connected pair graphs and at most one leaf per context
must only have pair types from the list. Leaves are forced in part of the samples. usage: graphtest.py LIST.txt SECONDS SEED [strict=1]"""
import sys,os,pickle,random,time; from collections import Counter
from itertools import combinations
S=os.environ.get('H33_WORK','.')+'/'; L=set(int(x) for x in open(S+sys.argv[1]).read().split()); T=float(sys.argv[2]); rnd=random.Random(int(sys.argv[3])); strict=int(sys.argv[4]) if len(sys.argv)>4 else 1
d=pickle.load(open(S+'F0.pkl','rb')); P={k:v[0] for k,v in d['pairs'].items()}
ctx=lambda v:v//10; pc=lambda x:bin(x).count('1'); mask=[sum(1<<v for v in range(10*c,10*c+10)) for c in range(3)]
def graph():
    N=[0]*30; pairs=[(i,j) for i in range(30) for j in range(i+1,30) if ctx(i)!=ctx(j)]; ban=set(); pre=[]
    mode=rnd.random(); leaves=rnd.choice((0,1,1,2,3)) if mode<.7 else 0
    for c in rnd.sample(range(3),leaves):
        i=10*c+rnd.randrange(10); o=rnd.choice([x for x in range(3) if x!=c]); b=10*o+rnd.randrange(10); pre.append((min(i,b),max(i,b))); ban|={(min(i,j),max(i,j)) for j in range(10*o,10*o+10) if j!=b}
    w=[rnd.random()**rnd.choice((1,2,3)) for _ in range(30)]; s=rnd.choice((0,.5,1,2)); rnd.shuffle(pairs); pairs.sort(key=lambda p:rnd.random()-s*(w[p[0]]+w[p[1]])*rnd.random())
    for i,j in pre+[p for p in pairs if p not in ban]+[p for p in pairs if p in ban]:
        if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
    return N
def good(N):
    for a in range(3):
        for b in range(3):
            if a==b: continue
            R=[N[10*a+i]&mask[b] for i in range(10)]
            if len(set(R))<10 or 0 in R or sum(pc(x)==1 for x in R)>1: return False
            U=[0]*1024
            for s in range(1,1023):
                l=s&-s; U[s]=U[s^l]|R[l.bit_length()-1]; k=pc(s)
                if pc(U[s])<k+(strict and 2<=k<=8): return False
                if k<10 and pc(U[s])==k and k in(1,9):    # connected pair graph: a tight set must not be isolated
                    V=U[s]; back=0
                    for v in range(10*b,10*b+10):
                        if V>>v&1: back|=N[v]&mask[a]
                    if back==sum(1<<(10*a+i) for i in range(10) if s>>i&1): return False
    for c in range(3):
        if sum(any(pc(N[v]&mask[b])==1 for b in range(3) if b!=c) for v in range(10*c,10*c+10))>1: return False
    return True
t=time.time(); n=ok=0; miss=Counter(); used=Counter(); lf=Counter(); ex=[]
while time.time()-t<T:
    n+=1; N=graph()
    if not good(N): continue
    ok+=1; lv=[v for v in range(30) if min(pc(N[v]&mask[b]) for b in range(3) if b!=ctx(v))==1]; lf[len(lv)]+=1
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A=ctx(i); B=ctx(j)
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]):
                q=[]
                for c in o:
                    x=N[i]&mask[c]&~(1<<j); y=N[j]&mask[c]&~(1<<i); q.append((pc(x&~y),pc(y&~x),pc(x&y)))
                key=((0,0) if A==B else (0,1),((0,1),) if N[i]>>j&1 else (),tuple(q)); r=P.get(key)
                if r is None or r not in L: miss[key]+=1
                else: used[r]+=1
    if miss and len(ex)<2: ex.append(N)
print('graphs',n,'usable',ok,'number of leaves',dict(lf),'types used',len(used),'of',len(L),'MISSING',len(miss),list(miss.items())[:5])
