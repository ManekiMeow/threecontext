# Rigorous interval branch-and-bound for  Phi = sum_{P in U*} (1 - 8T(1-T) v_a v_b) < target  on t in (1/2,1).
# Variables: T in [1/9,1/3]; per block K(p,p') (p<=p') the deficit u in [0,1] of the p-class; a=u/(1-u), a'=T^2/a.
# A box is discarded if (budget) infeasible, (balance) polygon-infeasible, (obj) Phi_hi < target, or
# (Y) [only if useY] tau_hi < N(T_hi) (the Y-inequality tau*t(1-t) >= 1/6 with tau = sum tan^2).
import os, sys, math
os.environ['OMP_NUM_THREADS']='1'
EPS=1e-9
def S(a): return 1.0 if a==math.inf else a/(1+a)
def Cf(a): return 0.0 if a==math.inf else 2*math.sqrt(a)/(1+a)
def Crange(a0,a1):
    lo=min(Cf(a0),Cf(a1))
    hi=Cf(a1) if a1<=1 else (Cf(a0) if a0>=1 else 1.0)
    return lo,hi
def aof(u): return math.inf if u>=1 else u/(1-u)
def Nof(T):
    den=(3*T+1)*(9*T-1)
    return math.inf if den<=0 else 24*T*T/den
def block(p,q,T0,T1,u0,u1):
    a0,a1=aof(u0),aof(u1)
    b0=0.0 if a1==math.inf else T0*T0/a1
    b1=math.inf if a0==0 else T1*T1/a0
    up0,up1=S(b0),S(b1)
    Blo=p*u0+q*up0; Bhi=p*u1+q*up1
    ca=Crange(a0,a1); cb=Crange(b0,b1)
    blo=p*ca[0]-q*cb[1]; bhi=p*ca[1]-q*cb[0]
    if blo>0: mlo,mhi=blo,bhi
    elif bhi<0: mlo,mhi=-bhi,-blo
    else: mlo,mhi=0.0,max(-blo,bhi)
    vv=(1-u1)*(1-up1)
    obj=p*q*(1-8*T0*(1-T0)*vv)
    tau=(p*a1+q*b1) if (a1<math.inf and b1<math.inf) else math.inf
    return Blo,Bhi,mlo,mhi,obj,tau
def test(pat,nf,box,target,useY):
    T0,T1=box[0]
    bl=[block(p,q,T0,T1,*box[1+i]) for i,(p,q) in enumerate(pat)]
    Blo=sum(x[0] for x in bl); Bhi=sum(x[1] for x in bl)
    if Blo>1+EPS: return 'budget'
    if nf==0 and Bhi<1-EPS: return 'budget'
    UFhi=max(0.0,1-Blo)
    if nf>0:
        x=min(UFhi/nf,0.5); Cmax=nf*2*math.sqrt(x*(1-x))
    else: Cmax=0.0
    mags=[(x[2],x[3]) for x in bl]
    tot=sum(h for l,h in mags)
    for l,h in mags:
        if l>tot-h+Cmax+EPS: return 'balance'
    obj=sum(x[4] for x in bl)
    if obj<target-EPS: return 'obj'
    if useY:
        tau=sum(x[5] for x in bl)
        if UFhi>=1: return None
        tau+=UFhi/(1-UFhi)
        if tau<Nof(T1)-EPS: return 'Y'
    return None
def blocks_list(maxev=10):
    res=[]; cand=[(p,q) for p in range(1,10) for q in range(p,10) if p+q<=maxev]
    def rec(start,used,cur):
        if cur: res.append(list(cur))
        for i in range(start,len(cand)):
            p,q=cand[i]
            if used+p+q<=maxev: cur.append((p,q)); rec(i,used+p+q,cur); cur.pop()
    rec(0,0,[]); return res
def run(pat,target,useY,maxboxes=2_000_000,Tlo=1/9,Thi=1/3):
    nf=10-sum(p+q for p,q in pat)
    init=[]
    K=16
    for k in range(K):
        init.append(((Tlo+k*(Thi-Tlo)/K,Tlo+(k+1)*(Thi-Tlo)/K),)+tuple((0.0,1.0) for _ in pat))
    stack=[(b,0) for b in init]; cnt={}; nb=0; unres=[]
    while stack:
        box,d=stack.pop(); nb+=1
        r=test(pat,nf,box,target,useY)
        if r: cnt[r]=cnt.get(r,0)+1; continue
        if nb>maxboxes or d>70: unres.append(box); continue
        # split: T relative width weighted, u widths
        w=[(box[0][1]-box[0][0])/(Thi-Tlo)*3]+[iv[1]-iv[0] for iv in box[1:]]
        k=max(range(len(w)),key=lambda i:w[i])
        lo,hi=box[k]; mid=(lo+hi)/2
        for part in ((lo,mid),(mid,hi)):
            nbx=list(box); nbx[k]=part; stack.append((tuple(nbx),d+1))
    return nb,cnt,unres
if __name__=='__main__':
    target=float(sys.argv[1]); useY=sys.argv[2]=='Y'
    pats=[b for b in blocks_list() if sum(p*q for p,q in b)>target]
    print(f"target={target} useY={useY} patterns={len(pats)}"); sys.stdout.flush()
    allok=True
    for pat in pats:
        nb,cnt,unres=run(pat,target,useY)
        ok=not unres; allok&=ok
        print(f"  {str(pat):26s} boxes={nb:8d} {cnt} {'OK' if ok else 'UNRESOLVED %d e.g. %s'%(len(unres),unres[0])}"); sys.stdout.flush()
    print("ALL RESOLVED" if allok else "SOME UNRESOLVED")
