# Refined Delta-bound test.  For realized U subset U* (G-orthogonal pairs), |Z| = n, s(U)=|U|-(45-3n):
#   sum_{P in U} w_P <= s(U) * max(1/2, K_neg),  K_neg = max over covered pairs of (-Dl_P)^+.
# Same-class pairs have Dl = 4u > 0; pairs of U* \ U have -Dl = w_P; other pairs: -Dl <= m_P := 4sqrt(u_a u_b)(sqrt(v_a v_b)-sqrt(u_a u_b)).
# G(K) = (45-3n)K + sum_{P in U*} min(0, w_P - K) is concave; Qt = min(G(1/2), G(Kt)), Kt = max(1/2, max_U* w, max_other m).
# Qt > 0 for every admissible configuration  =>  |Z| >= n+1.
import os, sys, math
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
n=int(sys.argv[1]) if len(sys.argv)>1 else 11
starts=int(sys.argv[2]) if len(sys.argv)>2 else 30
seed=int(sys.argv[3]) if len(sys.argv)>3 else 7
rng=np.random.default_rng(seed)
def blocks_list(maxev=10):
    res=[]; cand=[(p,q) for p in range(1,10) for q in range(p,10) if p+q<=maxev]
    def rec(start,used,cur):
        if cur: res.append(list(cur))
        for i in range(start,len(cand)):
            p,q=cand[i]
            if used+p+q<=maxev: cur.append((p,q)); rec(i,used+p+q,cur); cur.pop()
    rec(0,0,[]); return res
pats=[b for b in blocks_list() if sum(p*q for p,q in b)>=45-3*n]
def sig(x): return 1/(1+math.exp(-max(-50,min(50,x))))
def parts(z,pat,nf):
    T=1/9+(1/3-1/9)*sig(z[0])
    ws=z[1:1+len(pat)]; lf=z[1+len(pat):1+len(pat)+nf]
    cls=[]  # (u, count)
    pw=[]; mags=[]; B=0
    for (p,q),w in zip(pat,ws):
        w=max(-6,min(6,w))
        a=T*math.exp(2*w); ap=T*math.exp(-2*w); u=a/(1+a); up=ap/(1+ap)
        cls+=[(u,p),(up,q)]; B+=p*u+q*up
        pw.append((p*q,4*T*(1-T)*(1-u)*(1-up)))
        mags.append(abs(p*2*math.sqrt(a)/(1+a)-q*2*math.sqrt(ap)/(1+ap)))
    UF=max(0.0,1-B)
    if nf>0:
        e=np.exp(lf-np.max(lf)); fr=e/e.sum(); uF=list(UF*fr)
    else: uF=[]
    for x in uF: cls.append((x,1))
    mags+=[2*math.sqrt(max(0,x*(1-x))) for x in uF]
    M=max(mags); balviol=max(0.0,M-(sum(mags)-M))
    budviol=max(0.0,B-1) if nf>0 else abs(B-1)
    # m_P for pairs of different classes not in U*: classes 2i,2i+1 of block i are U*-partners
    nb=len(pat)
    def m(ua,ub): 
        return max(0.0,4*math.sqrt(ua*ub)*(math.sqrt((1-ua)*(1-ub))-math.sqrt(ua*ub)))
    mo=0.0
    for i in range(len(cls)):
        for j in range(i+1,len(cls)):
            if i<2*nb and j==i+1 and i%2==0: continue   # U* partners
            mo=max(mo,m(cls[i][0],cls[j][0]))
        if cls[i][1]>=2: pass  # same class: Dl>0
    wmax=max(w for c,w in pw)
    Kt=max(0.5,wmax,mo)
    G=lambda K:(45-3*n)*K+sum(c*min(0.0,w-K) for c,w in pw)
    Q=min(G(0.5),G(Kt))
    ndef=sum(c for (u,c) in cls if u>1e-9)
    return Q,budviol,balviol,T,ndef
def obj(z,pat,nf):
    Q,bv,av,T,nd=parts(z,pat,nf)
    return Q+2000*(bv+av)+ (100*(5-nd) if nd<5 else 0)
for pat in pats:
    nf=10-sum(p+q for p,q in pat)
    best=(math.inf,None)
    for s in range(starts):
        z0=np.concatenate([[rng.normal(0,2)],rng.normal(0,0.6,len(pat)),rng.normal(0,1,nf)])
        r=minimize(obj,z0,args=(pat,nf),method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-9,'fatol':1e-11})
        Q,bv,av,T,nd=parts(r.x,pat,nf)
        if bv<1e-7 and av<1e-7 and nd>=5 and Q<best[0]: best=(Q,(T,r.x))
    if best[1] is None: print(f"{str(pat):24s} no feasible point found"); continue
    T=best[1][0]
    flag='' if best[0]>0 else '   <-- NOT EXCLUDED'
    print(f"{str(pat):24s} min Qt_{n} = {best[0]:8.4f} at T={T:.4f} t={(3*T+1)/(12*T):.4f}{flag}"); sys.stdout.flush()
