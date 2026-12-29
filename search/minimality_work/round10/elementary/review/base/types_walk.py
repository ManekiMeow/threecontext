"""Control of Lemma 2 (list of pair types) on many graphs: random walk among maximal triangle-free (10,10,10) graphs with the facts 2, 4, 6 (Hall's condition only, not the strict form)
of conditions.txt, started at the random graphs of gen_graphs.py: delete a few edges, complete greedily in random order.  usage: types_walk.py SECONDS SEED"""
import sys,time,pickle; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); t0=time.time()
import random,numpy as np; from collections import Counter; from types_own import enumerate_types
S=set(enumerate_types()); T=float(sys.argv[1]); rng=random.Random(int(sys.argv[2])); MASK=[1023<<10*c for c in range(3)]; pc=int.bit_count; OTH=[(1,2),(0,2),(0,1)]
def facts(N):
    for v in range(30):
        for c in OTH[v//10]:
            if not N[v]&MASK[c]: return False
    for a in range(3):
        R=range(10*a,10*a+10)
        if sum(any(pc(N[v]&MASK[b])==1 for b in OTH[a]) for v in R)>1 or len({N[v] for v in R})<10: return False
        for b in OTH[a]:
            U=[0]*1024
            for s in range(1,1023):
                l=s&-s; U[s]=U[s^l]|N[10*a+l.bit_length()-1]&MASK[b]
                if pc(U[s])<pc(s): return False
    # x and y each the only neighbour of the other: excluded by fact 4 (p_x < p_y < p_x)
    for v in range(30):
        for c in OTH[v//10]:
            m=N[v]&MASK[c]
            if pc(m)==1 and pc(N[m.bit_length()-1]&MASK[v//10])==1: return False
    return True
def types(N):
    out=set(); cnt=lambda x,y,c:(pc(x&~y&MASK[c]),pc(y&~x&MASK[c]),pc(x&y&MASK[c]))
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10; x,y=N[i]&~(1<<j),N[j]&~(1<<i)
            for o in ([(A,)+OTH[A],(A,)+OTH[A][::-1]] if A==B else [(A,B,3-A-B)]): out.add(((0,0) if A==B else (0,1),((0,1),) if N[i]>>j&1 else (),tuple(cnt(x,y,c) for c in o)))
    return out
PAIRS=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]
start=[[sum(1<<j for j in range(30) if a[i,j]) for i in range(30)] for a in pickle.load(open('g_any.pkl','rb')).values()]; pool=[N for N in start if facts(N)]; print('start graphs',len(start),'with the facts',len(pool)); cur=[list(N) for N in pool]; n=ok=bad=0; seen=set(); different=set(); leaf=0; hi=Counter()
while time.time()-t0<T:
    k=rng.randrange(len(cur)); N=list(cur[k]); E=[(i,j) for i,j in PAIRS if N[i]>>j&1]; n+=1
    for i,j in rng.sample(E,rng.choice((1,2,3,5,8,12,20))): N[i]^=1<<j; N[j]^=1<<i
    P=PAIRS[:]; rng.shuffle(P)
    for i,j in P:
        if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
    if not facts(N): continue
    cur[k]=N; h=tuple(N)
    if h in different: continue
    different.add(h); ok+=1; q=types(N); seen|=q; m=q-S; leaf+=any(pc(N[v]&MASK[c])==1 for v in range(30) for c in OTH[v//10]); hi[max(pc(N[v]&MASK[c]) for v in range(30) for c in OTH[v//10])]+=1
    if m: bad+=1; print('NOT IN THE LIST',list(m)[:3],flush=True)
print('steps',n,'different graphs',ok,'with a leaf',leaf,'largest degree',dict(hi),'ordered types seen',len(seen),'of',len(S),'graphs with a type outside the list',bad,'%.0fs'%(time.time()-t0))
