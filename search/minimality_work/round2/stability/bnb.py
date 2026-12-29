# Rigorous (interval, monotonicity-based) branch-and-bound for claim (P):
# For T in [1/9, 1/3] (t in [1/2, 1]) and each minimal uncovered pattern with >= 13 pairs,
# the system  {budget sum sin^2 = 1, balance sum sin(2th)e^{i phi} = 0, tau >= N(T)}  is infeasible.
# N(T) = 24 T^2/((3T+1)(9T-1)) = 1/(6 t(1-t)), T = 1/(3(4t-1)).
# Parametrisation of a block K(p,p'): tan^2 of the p-class a = T e^{2w}, of the p'-class a' = T e^{-2w}.
import os, math, sys
os.environ['OMP_NUM_THREADS']='1'
EPS=1e-9
def S(a): return a/(1+a)
def Cf(a): return 2*math.sqrt(a)/(1+a)
def Crange(a0,a1):
    lo=min(Cf(a0),Cf(a1))
    if a1<=1: hi=Cf(a1)
    elif a0>=1: hi=Cf(a0)
    else: hi=1.0
    return lo,hi
def N_of_T(T):
    den=(3*T+1)*(9*T-1)
    return math.inf if den<=0 else 24*T*T/den
def block_bounds(p,q,T0,T1,w0,w1):
    a0,a1=T0*math.exp(2*w0),T1*math.exp(2*w1)
    b0,b1=T0*math.exp(-2*w1),T1*math.exp(-2*w0)
    Blo=p*S(a0)+q*S(b0); Bhi=p*S(a1)+q*S(b1)
    ca=Crange(a0,a1); cb=Crange(b0,b1)
    betalo=p*ca[0]-q*cb[1]; betahi=p*ca[1]-q*cb[0]
    if betalo>0: alo,ahi=betalo,betahi
    elif betahi<0: alo,ahi=-betahi,-betalo
    else: alo,ahi=0.0,max(-betalo,betahi)
    tauhi=p*a1+q*b1
    return Blo,Bhi,alo,ahi,tauhi
def excluded(pat,nF,box):
    T0,T1=box[0]
    Nlo=N_of_T(T1)  # N decreasing in T
    bl=[block_bounds(p,q,T0,T1,*box[1+i]) for i,(p,q) in enumerate(pat)]
    Blo=sum(x[0] for x in bl); Bhi=sum(x[1] for x in bl)
    tauhi=sum(x[4] for x in bl)
    if Blo>1+EPS: return 'budget'
    if nF==0:
        if Bhi<1-EPS: return 'budget<1'
        # two blocks: |beta1| = |beta2|
        (a1lo,a1hi),(a2lo,a2hi)=(bl[0][2],bl[0][3]),(bl[1][2],bl[1][3])
        if a1lo>a2hi+EPS or a2lo>a1hi+EPS: return 'balance'
        if tauhi<Nlo-EPS: return 'tau'
        return None
    Ulo=max(0.0,1-Bhi); Uhi=1-Blo
    if nF==1:
        # free event u in [Ulo,Uhi], C_e = 2 sqrt(u(1-u))
        def g(u): return 2*math.sqrt(max(0.0,u*(1-u)))
        if Uhi<=0.5: Clo,Chi=g(Ulo),g(Uhi)
        elif Ulo>=0.5: Clo,Chi=g(Uhi),g(Ulo)
        else: Clo,Chi=min(g(Ulo),g(Uhi)),1.0
        if len(pat)==1:
            alo,ahi=bl[0][2],bl[0][3]
            if alo>Chi+EPS or Clo>ahi+EPS: return 'balance'
        else:
            (a1lo,a1hi),(a2lo,a2hi)=(bl[0][2],bl[0][3]),(bl[1][2],bl[1][3])
            difflo=max(0.0,a1lo-a2hi,a2lo-a1hi)
            if Clo>a1hi+a2hi+EPS or difflo>Chi+EPS: return 'balance'
        if Uhi>=1: return None
        if tauhi+Uhi/(1-Uhi)<Nlo-EPS: return 'tau'
        return None
    if nF==2:
        alo=bl[0][2] if len(pat)==1 else None
        if len(pat)==1 and alo*alo>4*Uhi*(2-Uhi)+EPS: return 'balance'
        if Uhi>=1: return None
        if tauhi+Uhi/(1-Uhi)<Nlo-EPS: return 'tau'
        return None
    raise ValueError
def run(name,pat,W=4.0,maxdepth=60,Tlo=1/9,Thi=1/3):
    nF=10-sum(p+q for p,q in pat)
    stack=[((Tlo+k*(Thi-Tlo)/64,Tlo+(k+1)*(Thi-Tlo)/64),)+tuple((-W,W) for _ in pat) for k in range(64)]
    stack=[(b,0) for b in stack]
    counts={}; nboxes=0; unresolved=[]
    while stack:
        box,dep=stack.pop(); nboxes+=1
        r=excluded(pat,nF,box)
        if r: counts[r]=counts.get(r,0)+1; continue
        if dep>=maxdepth: unresolved.append(box); continue
        # split widest (relative) coordinate
        widths=[(box[0][1]-box[0][0])/(Thi-Tlo)*4]+[(iv[1]-iv[0])/(2*W) for iv in box[1:]]
        k=max(range(len(widths)),key=lambda i:widths[i])
        lo,hi=box[k]; mid=(lo+hi)/2
        for part in ((lo,mid),(mid,hi)):
            nb=list(box); nb[k]=part; stack.append((tuple(nb),dep+1))
        if nboxes>3_000_000: break
    print(f"{name}: nF={nF} boxes={nboxes} excluded={counts} unresolved={len(unresolved)}")
    if unresolved: print("   e.g.",unresolved[:3])
    sys.stdout.flush()
pats={'K27':[(2,7)],'K35':[(3,5)],'K44':[(4,4)],'K26+K11':[(2,6),(1,1)],'K34+K11':[(3,4),(1,1)],'K33+K22':[(3,3),(2,2)]}
only=sys.argv[1:] or list(pats)
for nm in only: run(nm,pats[nm])
