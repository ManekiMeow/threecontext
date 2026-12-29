"""Two contexts A (10), B (b) with graph H, third projection split into groups of events; a group is given by the A+B events its members may be adjacent to.
Maximize a linear functional; annealing over H (degrees 3..5 between A and B). Claims of C2, C3, C4, E3."""
import sys,time,numpy as np
sys.path.insert(0,'.'); from ipm import *
def group_red(H,groups):
    a,b=H.shape; n=a+b; ids={}
    def new(nm): ids[nm]=len(ids)+1
    E=np.zeros((n,n),bool); E[:a,a:]=H; E|=E.T
    for i in range(n): new(('p',i))
    for i in range(a):
        for j in range(a,n):
            if E[i,j]: new(('k',i,j))
    for g,S in enumerate(groups):
        for u,i in enumerate(S):
            for j in S[u:]:
                if not E[i,j]: new(('o',i,j,g))
    P=Prob(len(ids)+1); g_=lambda *x: ids.get(tuple(x))
    for i in range(n):
        oth=range(a,n) if i<a else range(a); own=range(a) if i<a else range(a,n)
        row={g_('p',i):-1.0}
        for j in oth:
            k=g_('k',min(i,j),max(i,j))
            if k: row[k]=1.0
        P.eq(row,0.0); row={g_('p',i):-1.0}
        for g,S in enumerate(groups):
            for j in own:
                k=g_('o',min(i,j),max(i,j),g)
                if k: row[k]=1.0
        P.eq(row,0.0)
        for g,S in enumerate(groups):
            if i not in S: continue
            row={}
            for j in own:
                k=g_('o',min(i,j),max(i,j),g)
                if k: row[k]=1.0
            for j in oth:
                k=g_('o',min(i,j),max(i,j),g)
                if k: row[k]=-1.0
            P.eq(row,0.0)
    P.eq({g_('p',i):1.0 for i in range(a)},1.0)
    blocks=[]; oa=np.r_[np.ones(a),np.zeros(b)]; ob=1-oa
    for g,S in enumerate(groups):
        S=list(S); d=(oa-ob)[S]; Q=comp([d]) ; pos={i:u for u,i in enumerate(S)}
        blocks.append((Q,[(k,[(pos[nm[1]],pos[nm[2]],1.0)]) for nm,k in ids.items() if nm[0]=='o' and nm[3]==g]))
    Q2=comp([oa,ob]); t=[(k,[(nm[1],nm[1],1.0)]) if nm[0]=='p' else (k,[(nm[1],nm[2],1.0)]) for nm,k in ids.items() if nm[0] in 'pk']
    t+=[(k,[(nm[1],nm[2],-1.0)]) for nm,k in ids.items() if nm[0]=='o']; blocks.append((Q2,t))
    R=Red(P,blocks); P.ids=ids; R.P=P; R.a=a; return R
def mass(R,g):   # p of a marked event = 1_A^T Om_g 1_A
    c=np.zeros(R.P.nv)
    for nm,k in R.P.ids.items():
        if nm[0]=='o' and nm[3]==g and nm[1]<R.a and nm[2]<R.a: c[k]=1.0 if nm[1]==nm[2] else 2.0
    return c
def value(H,groups,obj):
    R=group_red(H,groups); t,up,y,_=R.margin(2e-4,stop_above=5e-5)
    if t<2e-6:
        t,up,y,_=R.margin(4e-6,y=None,stop_above=2e-6)
        if t<1e-6: return None,t
    v,u,y,_=R.maximize(obj(R),y,0.0,tol=2e-4); return v,u
class Setup:
    def __init__(s,b,one,zero,groups,obj,claim): s.b=b;s.one=one;s.zero=zero;s.groups=groups;s.obj=obj;s.claim=claim
def pvec(R,rows,f=1.0,c=None):
    c=np.zeros(R.P.nv) if c is None else c
    for i in rows: c[R.P.ids['p',i]]+=f
    return c
B=lambda R,C:[(i,j) for i in R for j in C]
def third(k,l,b=10):   # marked event of C with k neighbours in A (rows 0..k-1) and l in B (columns 0..l-1)
    return B(range(k),range(l)),[list(range(k))+[10+j for j in range(l)],list(range(10+b))]
S={}
for k,l,cl in ((3,5,132/1250),(4,5,1013/10000),(3,3,71/640),(3,4,71/640)):
    z,g=third(k,l); S['x in C, degrees (%d,%d): p_x'%(k,l)]=Setup(10,[],z,g,lambda R:mass(R,0),cl)
for k in (3,4):
    z,g=third(k,5); S['x in C, degrees (%d,5): 18p_x+6p(N_A(x))'%k]=Setup(10,[],z,g,lambda R,k=k:pvec(R,range(k),6.0,18*mass(R,0)),4.0)
z,g=third(5,5); S['x in C, degrees (5,5): margin (claim: none)']=Setup(10,[],z,g,lambda R:mass(R,0),0)
al=list(range(20))
def pair(kind,b,T):
    al=list(range(10+b)); no=lambda *r:[i for i in al if i not in r]
    if kind=='inc':  # N_B(0) = T, N_B(1) = T+1 more ; C lists reversed: group {0 only} allowed, {1 only} absent
        one=B((0,1),range(T))+[(1,T)]; zero=[(0,j) for j in range(T,b)]+[(1,j) for j in range(T+1,b)]; return one,zero,[no(0,1),no(1),al]
    one=B((0,1),range(T-1))+[(0,T-1),(1,T)]; zero=[(0,j) for j in range(T,b)]+[(1,T-1)]+[(1,j) for j in range(T+1,b)]; return one,zero,[no(0,1),no(0),no(1),al]
for b in (10,11):
    for T in (3,4):
        o,z,g=pair('inc',b,T); S['inclusion %d in %d, |B|=%d: p_x+p_y'%(T,T+1,b)]=Setup(b,o,z,g,lambda R:pvec(R,(0,1)),4/25)
    for T in (3,4,5):
        o,z,g=pair('exch',b,T); S['exchange of one, lists of %d, |B|=%d: p_x+p_y'%(T,b)]=Setup(b,o,z,g,lambda R:pvec(R,(0,1)),37/200)
if __name__=='__main__':
    names=sys.argv[3].split(';'); T=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[1])); lo,hi=3,5
    todo=[(k,s) for k,s in S.items() if any(k.startswith(n) for n in names)]
    for name,s in todo:
        t0=time.time(); b=s.b; fixed=np.zeros((10,b),int)
        for i,j in s.one: fixed[i,j]=1
        for i,j in s.zero: fixed[i,j]=-1
        free=[(i,j) for i in range(10) for j in range(b) if not fixed[i,j]]
        pen=lambda H:int(np.maximum(0,lo-H.sum(1)).sum()+np.maximum(0,H.sum(1)-hi).sum()+np.maximum(0,lo-H.sum(0)).sum()+np.maximum(0,H.sum(0)-hi).sum())
        f=lambda r:r[0] if r[0] is not None else -1+30*r[1]
        best=(-9,None); n=feas=0; bm=-9
        while time.time()-t0<T/len(todo):
            H=fixed==1
            for i,j in free: H[i,j]=rng.random()<0.3
            p=pen(H)
            while p:
                i,j=free[rng.integers(len(free))]; H[i,j]^=True; q=pen(H)
                if q<=p or rng.random()<0.02: p=q
                else: H[i,j]^=True
            r=value(H,s.groups,s.obj); v=f(r); temp=.02*max(1,s.claim); stall=0
            while time.time()-t0<T/len(todo) and stall<80:
                for _ in range(300):
                    G=H.copy()
                    for i,j in [free[k] for k in rng.integers(len(free),size=rng.integers(1,5))]: G[i,j]^=True
                    if pen(G)==0 and (G!=H).any(): break
                else: break
                r=value(G,s.groups,s.obj); w=f(r); n+=1; feas+=r[0] is not None
                if r[0] is None: bm=max(bm,r[1])
                if w>v or rng.random()<np.exp((w-v)/temp):
                    if w>v+1e-6: stall=0
                    H,v=G,w
                else: stall+=1
                temp=max(temp*.97,5e-4*max(1,s.claim))
                if v>best[0]: best=(v,int(H.sum()),H.sum(1).tolist(),H.sum(0).tolist())
        print(name,'| claim <',round(s.claim,6),'| evaluations',n,'feasible',feas,'| largest','none feasible, best margin %.5f'%bm if feas==0 else (round(float(best[0]),6),best[1:]),flush=True)
