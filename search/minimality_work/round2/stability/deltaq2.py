# Penalised local optimisation of Q_n over all block patterns (see deltaq.py), t in (1/2,1).
import os, sys, math
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize
n=int(sys.argv[1]) if len(sys.argv)>1 else 11
starts=int(sys.argv[2]) if len(sys.argv)>2 else 30
rng=np.random.default_rng(7)
def blocks_list(maxev=10):
    res=[]; cand=[(p,q) for p in range(1,10) for q in range(p,10) if p+q<=maxev]
    def rec(start,used,cur):
        if cur: res.append(list(cur))
        for i in range(start,len(cand)):
            p,q=cand[i]
            if used+p+q<=maxev: cur.append((p,q)); rec(i,used+p+q,cur); cur.pop()
    rec(0,0,[]); return res
pats=[b for b in blocks_list() if sum(p*q for p,q in b)>=45-3*n]
def unpack(z,pat,nf):
    T=1/9+(1/3-1/9)/(1+math.exp(-z[0]))
    ws=z[1:1+len(pat)]
    lf=z[1+len(pat):1+len(pat)+nf]
    return T,ws,lf
def parts(z,pat,nf):
    T,ws,lf=unpack(z,pat,nf)
    us=[]; pw=[]; mags=[]; B=0
    for (p,q),w in zip(pat,ws):
        w=max(-6,min(6,w))
        a=T*math.exp(2*w); ap=T*math.exp(-2*w); u=a/(1+a); up=ap/(1+ap)
        us+=[u]*p+[up]*q; B+=p*u+q*up
        pw.append((p*q,4*T*(1-T)*(1-u)*(1-up)))
        mags.append(abs(p*2*math.sqrt(a)/(1+a)-q*2*math.sqrt(ap)/(1+ap)))
    UF=max(0.0,1-B)
    if nf>0:
        e=np.exp(lf-np.max(lf)); fr=e/e.sum(); uF=list(UF*fr)
    else: uF=[]
    us+=uF; mags+=[2*math.sqrt(max(0,x*(1-x))) for x in uF]
    M=max(mags); balviol=max(0.0,M-(sum(mags)-M))
    budviol=max(0.0,B-1) if nf>0 else abs(B-1)
    s=sorted(us,reverse=True); K=max(0.5,4*math.sqrt(s[0]*s[1]))
    Q=(45-3*n)*K+sum(c*min(0.0,wP-K) for c,wP in pw)
    ndef=sum(1 for x in us if x>1e-9)
    return Q,budviol,balviol,T,ndef
def obj(z,pat,nf):
    Q,bv,av,T,nd=parts(z,pat,nf)
    return Q+2000*(bv+av)
res=[]
for pat in pats:
    nf=10-sum(p+q for p,q in pat)
    best=(math.inf,None)
    for s in range(starts):
        z0=np.concatenate([[rng.normal(0,2)],rng.normal(0,0.6,len(pat)),rng.normal(0,1,nf)])
        r=minimize(obj,z0,args=(pat,nf),method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-9,'fatol':1e-11})
        Q,bv,av,T,nd=parts(r.x,pat,nf)
        if bv<1e-7 and av<1e-7 and nd>=5 and Q<best[0]: best=(Q,(T,r.x))
    if best[1] is None: print(f"{str(pat):24s} no feasible point found"); continue
    T=best[1][0]
    print(f"{str(pat):24s} min Q_{n} = {best[0]:8.4f} at T={T:.4f} t={(3*T+1)/(12*T):.4f}"); sys.stdout.flush()
