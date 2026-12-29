"""Attack on T1: nine events (rows 0..8) facing ten columns, row 9 = merged rest without graph conditions. minimize its mass."""
import sys,time,numpy as np
sys.path.insert(0,'.'); from ipm import *; from gen import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); lo,hi=int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(seed); t0=time.time()
def val(H):
    R=two_red(H,(9,)); t,up,y,_=R.margin(1e-4,stop_above=2e-4)
    if t<1e-6: return None,t
    obj=np.zeros(R.P.nv); obj[R.P.ids['p',9]]=-1
    v,u,y,_=R.maximize(obj,y,0.0,tol=2e-5); return -v,-u     # upper value attained, lower bound
def step(H):
    G=H.copy(); k=rng.integers(3)
    for _ in range(80):
        i=rng.integers(9); j=rng.integers(10)
        if k==0:
            i2=rng.integers(9); l=rng.integers(10)
            if G[i,j] and G[i2,l] and not G[i,l] and not G[i2,j]: G[i,j]=G[i2,l]=False; G[i,l]=G[i2,j]=True; return G
        elif k==1:
            l=rng.integers(10)
            if G[i,j] and not G[i,l]: G[i,j]=False; G[i,l]=True; return G
        else:
            if G[i,j] and G[i].sum()>lo: G[i,j]=False; return G
            if not G[i,j] and G[i].sum()<hi: G[i,j]=True; return G
    return G
best=(9,None); n=0; feas=0
while time.time()-t0<T:
    H=np.zeros((10,10),bool)
    for i in range(9): H[i,rng.permutation(10)[:rng.integers(lo,min(hi,5))]]=True
    H[9]=False; f=lambda r:(r[0] if r[0] is not None else 0.2-20*r[1])
    v=f(val(H)); temp=0.004; stall=0
    while time.time()-t0<T and stall<150:
        G=step(H); w=f(val(G)); n+=1; feas+= w<0.2
        if w<v or rng.random()<np.exp((v-w)/temp):
            if w<v-1e-6: stall=0
            H,v=G,w
        else: stall+=1
        temp=max(temp*0.98,0.0001)
        if v<best[0]: best=(v,[int(sum(1<<j for j in range(10) if H[i,j])) for i in range(9)],H[:9].sum(1).tolist(),H[:9].sum(0).tolist())
print('claim: mass of the rest >',2431/90000,'| evaluations',n,'feasible',feas,'smallest found',best)
