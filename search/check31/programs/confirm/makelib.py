"""Library of pairs of tens (degrees 3..5) for which two contexts plus an arbitrary third projection are feasible with interior."""
import sys,time,json,numpy as np
sys.path.insert(0,'.'); from ipm import *; from gen import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time(); lib={}
start=[[269,209,138,164,912,588,354,56,22,547],[808,267,114,28,577,37,646,200,400,324],[45,424,212,74,337,864,536,50,641,774],[610,648,432,801,44,324,89,532,131,282]]
def step(H,lo=3,hi=5):
    if rng.random()<.5: return move(H,rng,lo,hi)
    G=H.copy()
    for _ in range(60):
        i,j=rng.integers(10,size=2)
        if not G[i,j] and G[i].sum()<hi and G[:,j].sum()<hi: G[i,j]=True; return G
        if G[i,j] and G[i].sum()>lo and G[:,j].sum()>lo: G[i,j]=False; return G
    return G
n=0
while time.time()-t0<T:
    if rng.random()<.5: H=np.array([[bool(m>>j&1) for j in range(10)] for m in start[rng.integers(len(start))]])
    else: H=mix(rand_bip(rng,int(rng.integers(33,41))),rng,30,3,5)
    v=two_red(H).margin(3e-5)[0]; temp=.0008; t1=time.time()
    while time.time()-t1<20 and time.time()-t0<T:
        G=step(H); w=two_red(G).margin(3e-5,stop_above=5e-4)[0]; n+=1
        if w>1e-5: lib[tuple(int(sum(1<<j for j in range(10) if G[i,j])) for i in range(10))]=float(w)
        ref=min(v,3e-4)   # above this level wander freely
        if w>ref or rng.random()<np.exp((w-ref)/temp): H,v=G,w
        temp=max(temp*.97,1.5e-4)
json.dump([[list(k),v] for k,v in lib.items()],open('lib_%d.json'%seed,'w'))
import collections
print('evaluations',n,'feasible graphs',len(lib),'by edges',dict(sorted(collections.Counter(sum(bin(m).count('1') for m in k) for k in lib).items())))
