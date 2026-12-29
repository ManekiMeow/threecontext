"""control of the inequalities behind the rows on genuine paradoxes: H33 (contexts of 9, 12, 12 events) and random splittings of its events.
Only the trace of 4E^2 on a context, |B|-9, depends on the size of the context (it is 1 for ten events).  All matrices are computed for every order of the contexts and every event, not averaged."""
import numpy as np
from itertools import permutations,product
def h33():
    """nine points of the affine plane of order three, twelve lines in two copies; point on line 1/36, parallel lines 1/24"""
    pts=list(product(range(3),repeat=2)); lines=[frozenset(p for p in pts if (a*p[0]+b*p[1])%3==c) for a,b in ((1,0),(0,1),(1,1),(1,2)) for c in range(3)]; n=33; F=np.zeros((n,n)); C=[list(range(9)),list(range(9,21)),list(range(21,33))]
    for i in range(9): F[i,i]=1/9
    for k in (9,21):
        for j,l in enumerate(lines):
            F[k+j,k+j]=1/12
            for i,p in enumerate(pts):
                if p in l: F[i,k+j]=F[k+j,i]=1/36
    for j,l in enumerate(lines):
        for k,m in enumerate(lines):
            if l!=m and not l&m: F[9+j,21+k]=F[21+k,9+j]=1/24
    return C,F
def split(C,F,x,t,rng=None):
    """event x becomes two events t f_x + ..., (1-t) f_x + ... with the same neighbours"""
    n=len(F); G=np.zeros((n+1,n+1)); G[:n,:n]=F; G[n,:n]=(1-t)*F[x]; G[:n,n]=(1-t)*F[x]; G[x]*=t; G[:,x]*=t; G[x,n]=G[n,x]=0; G[x,x]=t*F[x,x]; G[n,n]=(1-t)*F[x,x]; return [c+[n] if x in c else list(c) for c in C],G
def check(C,F):
    n=len(F); p=np.diag(F).copy(); adj=(abs(F)>1e-13)&~np.eye(n,dtype=bool); I=np.eye(n); assert abs(F[C[0]].sum(0)-F[C[1]].sum(0)).max()<1e-12 and abs(F[C[0]].sum(0)-F[C[2]].sum(0)).max()<1e-12 and np.linalg.eigvalsh(F)[0]>-1e-12 and not np.any((adj.astype(int)@adj)*adj)
    P=[np.diag(np.isin(np.arange(n),c)/p)@F for c in C]; psi=I[C[0]].sum(0); S=2*sum(P)-3*I-3*np.outer(psi,psi@F); g=lambda X:X.T@F@X; d=1-9*p; low=dict(lemma=0.,formula=0.,cauchy=9.,context=9.,neighbours=9.,complement=9.,mass=9.)
    for a,b,c in permutations(range(3)):
        A,B,K=C[a],C[b],C[c]; PA,PB,PC=P[a],P[b],P[c]; tr=len(B)-9
        for i in A:
            f=I[i]; gi=f/np.sqrt(p[i]); low['lemma']=max(low['lemma'],abs(g((S@gi)[:,None])[0,0]-d[i])); s2=S@S@gi; u,v=PB@gi,PC@gi; U,V,z,w=u-PA@u,v-PA@v,PC@u,PB@v; N=[y for y in B if adj[i,y]]; nb=I[N].sum(0); W=np.array([nb,PB@f]).T; T=g(W); G=g(S@W); D=d[N].sum(); m=p[N].sum(); Ps=np.outer(psi@F@W,psi@F@W)
            for y in B:
                r=1/np.sqrt(p[y]); q=lambda x:r*(F[y]@x); e=q(s2); low['formula']=max(low['formula'],abs(e-(q(gi)+4*q(w)-9*np.sqrt(p[i]*p[y])-4*(q(U)+q(V)-q(z))))); low['cauchy']=min(low['cauchy'],d[i]*d[y]-e*e)
            low['context']=min(low['context'],np.linalg.eigvalsh(tr*(T-Ps)-G)[0]); low['neighbours']=min(low['neighbours'],np.linalg.eigvalsh(D*T-G)[0]); low['complement']=min(low['complement'],(tr-D)*(1-m)-G[0,0]); low['mass']=min(low['mass'],1/9-p[i])
    return low
if __name__=='__main__':
    rng=np.random.default_rng(1); C,F=h33(); print('H33',{k:float('%.2g'%v) for k,v in check(C,F).items()}); tot=None
    for k in range(40):
        D,G=[list(c) for c in C],F
        for _ in range(rng.integers(1,8)): D,G=split(D,G,int(rng.integers(len(G))),rng.uniform(.1,.9))
        r=check(D,G); tot=r if tot is None else {a:(max if a in ('lemma','formula') else min)(tot[a],r[a]) for a in r}
    print('40 random splittings: largest deviations of the two identities and smallest values of the five nonnegative expressions',{k:float('%.2g'%v) for k,v in tot.items()})
