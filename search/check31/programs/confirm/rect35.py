"""x in the third context with k neighbours in A (rows 0..k-1) and five in B (columns 0..4), A, B tens, degrees 3..5. Find feasible H, then maximize p_x and 18p_x+6p(N_A(x))."""
import sys,time,json,numpy as np
sys.path.insert(0,'.'); from marked import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); k=int(sys.argv[3]); rng=np.random.default_rng(seed); t0=time.time(); lo,hi=3,5
free=[(i,j) for i in range(10) for j in range(10) if not (i<k and j<5)]
pen=lambda H:int(np.maximum(0,lo-H.sum(1)).sum()+np.maximum(0,H.sum(1)-hi).sum()+np.maximum(0,lo-H.sum(0)).sum()+np.maximum(0,H.sum(0)-hi).sum())
S=list(range(k))+[10+j for j in range(5)]; groups=[S,list(range(20))]
def caps(H):
    base=two_red(H); t,up,y,_=base.margin(1e-5); x0=base.x(y); G=group_red(H,groups); x=np.zeros(G.P.nv); d=np.array([1.0 if i<10 else -1.0 for i in S]); Z=(np.eye(len(S))-np.outer(d,d)/len(S))*t*.4
    for nm,kk in G.P.ids.items():
        if nm[0] in 'pk': x[kk]=x0[base.P.ids[nm]]
        else:
            z=Z[S.index(nm[1]),S.index(nm[2])] if nm[1] in S and nm[2] in S else 0.0; x[kk]=z if nm[3]==0 else x0[base.P.ids[('o',nm[1],nm[2])]]-z
    yy=G.N.T@(x-G.x0); out=[]
    for obj in (mass(G,0),pvec(G,range(k),6.0,18*mass(G,0))): v,u,_,_=G.maximize(obj,yy,0.0,tol=3e-4); out.append((round(float(v),5),round(float(u),5)))
    return out
def newH():
    H=np.zeros((10,10),bool)
    for i,j in free: H[i,j]=rng.random()<0.33
    p=pen(H)
    while p:
        i,j=free[rng.integers(len(free))]; H[i,j]^=True; q=pen(H)
        if q<=p or rng.random()<0.02: p=q
        else: H[i,j]^=True
    return H
n=0; best=-9; found={}; bestcap=[(-9,-9),(-9,-9)]
while time.time()-t0<T:
    H=newH(); v=two_red(H).margin(5e-5)[0]; temp=.0008; stall=0
    while time.time()-t0<T and stall<160:
        for _ in range(300):
            G=H.copy()
            for i,j in [free[q] for q in rng.integers(len(free),size=rng.integers(1,5))]: G[i,j]^=True
            if pen(G)==0 and (G!=H).any(): break
        else: break
        w=two_red(G).margin(3e-5)[0]; n+=1
        if w>1e-5:
            key=tuple(int(sum(1<<j for j in range(10) if G[i,j])) for i in range(10))
            if key not in found and len(found)<25:
                found[key]=(round(float(w),6),caps(G)); bestcap=[max(a,b) for a,b in zip(bestcap,found[key][1])]
        if w>v or rng.random()<np.exp((w-v)/temp):
            if w>v+1e-6: stall=0
            H,v=G,w
        else: stall+=1
        temp=max(temp*.98,3e-5); best=max(best,v)
print('degrees (%d,5)'%k,'evaluations',n,'best margin',round(float(best),6),'feasible',len(found),'| p_x: claim <',{3:.1056,4:.1013}[k],'largest',bestcap[0],'| 18p+6M: claim < 4, largest',bestcap[1])
print(list(found.items())[:3])
