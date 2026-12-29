"""Largest margin over pairs of tens that contain a forbidden configuration (claims: always < 0)."""
import sys,time,numpy as np
sys.path.insert(0,'.'); from ipm import *
rng=np.random.default_rng(int(sys.argv[1])); T=float(sys.argv[2])
def run(name,one,zero,lo,hi,T,lohi_cols=None):
    """one/zero: sets of forced edges/non-edges"""
    t0=time.time(); best=(-9,None); n=0
    fixed=np.zeros((10,10),int)
    for i,j in one: fixed[i,j]=1
    for i,j in zero: fixed[i,j]=-1
    free=[(i,j) for i in range(10) for j in range(10) if not fixed[i,j]]
    def pen(H): r=H.sum(1);c=H.sum(0); return int(np.maximum(0,lo-r).sum()+np.maximum(0,r-hi).sum()+np.maximum(0,lo-c).sum()+np.maximum(0,c-hi).sum())
    while time.time()-t0<T:
        H=fixed==1
        for i,j in free: H[i,j]=rng.random()<0.3
        p=pen(H); it=0
        while p and it<20000:
            i,j=free[rng.integers(len(free))]; H[i,j]^=True; q=pen(H); it+=1
            if q<=p or rng.random()<0.02: p=q
            else: H[i,j]^=True
        if p: print(name,'no graph with these degrees found'); return
        v=two_red(H).margin(5e-5)[0]; temp=0.0008; stall=0
        while time.time()-t0<T and stall<100:
            G=H.copy(); ok=False
            for _ in range(200):
                G=H.copy()
                for i,j in [free[k] for k in rng.integers(len(free),size=rng.integers(1,5))]: G[i,j]^=True
                if pen(G)==0 and (G!=H).any(): ok=True; break
            if not ok: stall+=1; continue
            w=two_red(G).margin(5e-5)[0]; n+=1
            if w>v or rng.random()<np.exp((w-v)/temp):
                if w>v+1e-6: stall=0
                H,v=G,w
            else: stall+=1
            temp=max(temp*0.98,0.00003)
            if v>best[0]: best=(round(v,6),H.sum(1).tolist(),H.sum(0).tolist())
    print(name,'evaluations',n,'largest margin',best,flush=True)
B=lambda R,C:[(i,j) for i in R for j in C]
tests=[('zero 3x5 rectangle, 3..5',[],B(range(3),range(5)),3,5),('zero 4x5 rectangle, 3..5',[],B(range(4),range(5)),3,5)] if len(sys.argv)>3 else [('3x3 block, degrees 3..4',B(range(3),range(3)),[],3,4),
('3x4 block, degrees 3..5',B(range(3),range(4)),[],3,5),
('zero 5x5 rectangle (E1), 3..5',[],B(range(5),range(5)),3,5),
('zero 6x4 rectangle (E1), 3..5',[],B(range(6),range(4)),3,5),
('zero 7x3 rectangle (E1), 3..5',[],B(range(7),range(3)),3,5),
('zero 7x3 rectangle (E1), 2..7',[],B(range(7),range(3)),2,7),
('equal lists of size 3',B((0,1),range(3)),B((0,1),range(3,10)),3,5),
('equal lists of size 4',B((0,1),range(4)),B((0,1),range(4,10)),3,5)]
for t in tests: run(*t,T/len(tests))
