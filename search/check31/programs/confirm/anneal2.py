import sys,time,numpy as np
sys.path.insert(0,'.'); from ipm import *; from gen import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); lo,hi=int(sys.argv[3]),int(sys.argv[4]); emin,emax=int(sys.argv[5]),int(sys.argv[6]); rng=np.random.default_rng(seed); t0=time.time()
def step(H):
    k=rng.integers(4)
    if k<2: return move(H,rng,lo,hi)
    G=H.copy()
    for _ in range(60):
        i,j=rng.integers(10,size=2)
        if k==2 and not G[i,j] and G[i].sum()<hi and G[:,j].sum()<hi and G.sum()<emax: G[i,j]=True; return G
        if k==3 and G[i,j] and G[i].sum()>lo and G[:,j].sum()>lo and G.sum()>emin: G[i,j]=False; return G
    return G
best=(-9,None); n=0; hist={}
while time.time()-t0<T:
    H=mix(rand_bip(rng,int(rng.integers(max(emin,30),min(emax,50)+1)),lo,hi),rng,50,lo,hi); v=two_red(H).margin(2e-5)[0]; temp=0.0008; stall=0
    while time.time()-t0<T and stall<120:
        G=step(H)
        if (G==H).all(): continue
        w=two_red(G).margin(2e-5)[0]; n+=1; e=int(G.sum()); hist[e]=max(hist.get(e,-9),w)
        if w>v or rng.random()<np.exp((w-v)/temp):
            if w>v+1e-6: stall=0
            H,v=G,w
        else: stall+=1
        temp=max(temp*0.985,0.00003)
        if v>best[0]: best=(v,[int(sum(1<<j for j in range(10) if H[i,j])) for i in range(10)],int(H.sum()))
print('evaluations',n,'best',best); print({k:round(v,5) for k,v in sorted(hist.items())})
