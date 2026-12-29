import numpy as np
def circ(d): return np.array([[((j-i)%10) in range(d) for j in range(10)] for i in range(10)])
def rand_bip(rng,e,lo=3,hi=5,steps=400,a=10,b=10):
    """random a x b graph with e edges and degrees in [lo,hi]: start from lo-regular (a=b), add edges, then switch"""
    d=e//10; H=circ(d)
    miss=e-H.sum()
    while miss:
        i,j=rng.integers(a),rng.integers(b)
        if not H[i,j] and H[i].sum()<hi and H[:,j].sum()<hi: H[i,j]=True; miss-=1
    return mix(H,rng,steps,lo,hi)
def move(H,rng,lo=3,hi=5):
    a,b=H.shape; G=H.copy(); k=rng.integers(3)
    if k==0:   # 2-switch
        for _ in range(50):
            i,k2=rng.integers(a,size=2); j,l=rng.integers(b,size=2)
            if G[i,j] and G[k2,l] and not G[i,l] and not G[k2,j]:
                G[i,j]=G[k2,l]=False; G[i,l]=G[k2,j]=True; return G
    else:      # move one edge
        for _ in range(50):
            i,k2=rng.integers(a,size=2); j,l=rng.integers(b,size=2)
            if G[i,j] and not G[k2,l]:
                G[i,j]=False; G[k2,l]=True
                if G.sum(1).min()>=lo and G.sum(1).max()<=hi and G.sum(0).min()>=lo and G.sum(0).max()<=hi: return G
                G[i,j]=True; G[k2,l]=False
    return G
def mix(H,rng,steps,lo,hi):
    for _ in range(steps): H=move(H,rng,lo,hi)
    return H
