# Numerical exploration of the Delta-bound (S18, t in (1/2,1), >=5 deficient events).
# For a configuration (classes/blocks of G-orthogonal events + free events) and |Z| = n:
#   Q_n = (45-3n) K + sum_{P in U*} min(0, w_P - K),  w_P = 4T(1-T)(1-u_a)(1-u_b),  K = max(1/2, 4 sqrt(u1 u2)).
# Q_n > 0 for all admissible configurations  =>  |Z| >= n+1.
import os, sys, math, itertools
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
n=int(sys.argv[1]) if len(sys.argv)>1 else 11
def blocks_list(maxev=10):
    res=[]
    cand=[(p,q) for p in range(1,10) for q in range(p,10) if p+q<=maxev]
    def rec(start,used,cur):
        if cur: res.append(list(cur))
        for i in range(start,len(cand)):
            p,q=cand[i]
            if used+p+q<=maxev:
                cur.append((p,q)); rec(i,used+p+q,cur); cur.pop()
    rec(0,0,[])
    return res
pats=[b for b in blocks_list() if sum(p*q for p,q in b)>=45-3*n]
print("n=",n," patterns:",len(pats))
def evalQ(pat,T,ws,uF):
    us=[]; pairsw=[]; mags=[]
    for (p,q),w in zip(pat,ws):
        a=T*math.exp(2*w); ap=T*math.exp(-2*w)
        u=a/(1+a); up=ap/(1+ap)
        us+= [u]*p+[up]*q
        pairsw.append((p*q,4*T*(1-T)*(1-u)*(1-up)))
        mags.append(abs(p*2*math.sqrt(a)/(1+a)-q*2*math.sqrt(ap)/(1+ap)))
    us+=list(uF)
    mags+=[2*math.sqrt(x*(1-x)) for x in uF]
    if abs(sum(us)-1)>1e-9: return None
    M=max(mags); 
    if M>sum(mags)-M+1e-12: return None   # balance (polygon inequality) infeasible
    if sum(1 for x in us if x>1e-12)<5: return None
    s=sorted(us,reverse=True); K=max(0.5,4*math.sqrt(s[0]*s[1]))
    Q=(45-3*n)*K+sum(cnt*min(0.0,wP-K) for cnt,wP in pairsw)
    return Q
def sample(pat):
    nf=10-sum(p+q for p,q in pat)
    for _ in range(200):
        T=1/9+(1/3-1/9)*rng.random()**2
        ws=rng.uniform(-1.5,1.5,size=len(pat))
        B=0
        for (p,q),w in zip(pat,ws):
            a=T*math.exp(2*w); ap=T*math.exp(-2*w); B+=p*a/(1+a)+q*ap/(1+ap)
        if B>1: continue
        if nf==0:
            if abs(B-1)>1e-9: 
                # fix by scaling w of first block? just skip; use refine instead
                continue
            uF=[]
        else:
            uF=list((1-B)*rng.dirichlet(np.ones(nf)*rng.uniform(0.2,3)))
        return T,ws,uF
    return None
def project_budget(pat,T,ws,nf):
    # for nf==0: adjust w of first block by bisection so that budget = 1 (if possible)
    def bud(w0):
        B=0
        for i,((p,q),w) in enumerate(zip(pat,ws)):
            ww=w0 if i==0 else w
            a=T*math.exp(2*ww); ap=T*math.exp(-2*ww); B+=p*a/(1+a)+q*ap/(1+ap)
        return B
    # budget as function of w0 is unimodal (convex-like); search minimum then bisection on right side
    grid=np.linspace(-3,3,601); vals=[bud(g) for g in grid]; i0=int(np.argmin(vals))
    if vals[i0]>1: return None
    side=rng.integers(2)
    lo,hi=(grid[i0],3.0) if side==0 else (-3.0,grid[i0])
    flo,fhi=bud(lo)-1,bud(hi)-1
    if flo*fhi>0: return None
    for _ in range(80):
        mid=(lo+hi)/2; fm=bud(mid)-1
        if (fm>0)==(fhi>0): hi,fhi=mid,fm
        else: lo,flo=mid,fm
    ws=np.array(ws,float); ws[0]=(lo+hi)/2; return ws
worst={}
for pat in pats:
    nf=10-sum(p+q for p,q in pat)
    best=(math.inf,None)
    tries=0
    while tries<4000:
        tries+=1
        T=1/9+(1/3-1/9)*rng.random()**2
        ws=rng.uniform(-1.5,1.5,size=len(pat))
        if nf==0:
            ws=project_budget(pat,T,ws,nf)
            if ws is None: continue
            uF=[]
            B=1.0
        else:
            B=0
            for (p,q),w in zip(pat,ws):
                a=T*math.exp(2*w); ap=T*math.exp(-2*w); B+=p*a/(1+a)+q*ap/(1+ap)
            if B>1: continue
            uF=list((1-B)*rng.dirichlet(np.ones(nf)*rng.uniform(0.2,3)))
        Q=evalQ(pat,T,ws,uF)
        if Q is None: continue
        if Q<best[0]: best=(Q,(T,list(ws),uF))
    worst[str(pat)]=best
    if best[1] is not None:
        T=best[1][0]
        print(f"{str(pat):28s} min Q_{n} = {best[0]:.4f}  at T={T:.4f} (t={(3*T+1)/(12*T):.4f})")
    else:
        print(f"{str(pat):28s} no feasible sample")
    sys.stdout.flush()
