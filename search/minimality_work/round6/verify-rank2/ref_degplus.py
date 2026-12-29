"""Referee checks of RK2-DEG+ and RK2-D5 (combinatorics).
(1) exhaustive DFS: supports on 10 A-events (any |X|), all degrees <= 3, I and S disjoint with |S| = j, |I| = i such that every a in I shares an
    X-neighbour with every b outside S + a.  Claim: none for j <= 2; for j = 3 no X-event can meet both S and T = A - S (support disconnected).
(2) (j,i) = (4,6): complete enumeration of the block systems on T = I (6 points, blocks of size <= 3 = traces N_A(x) cap T, every point in at most
    three blocks, every pair covered): numbers (n_3, n_2, n_1) and the structure of the 2-blocks.
(3) certificates V of the cases alpha, beta, exact fractions: ||K||^2 <= 1 for the S x T block K, supports, values of the bound.
(4) random supports with degrees <= 3 (connected) and random/extreme deficits: (3/4) max sum w by LP against 7/12; RK2-D5: supports with
    sum (|N_A(x)|-1) <= 4 have def = 0."""
import itertools, os, sys
from fractions import Fraction as F
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
def dfs3(i,j=3):
    """all minimal block systems (blocks = N_A(x), size <= 3, every A-event in at most 3 blocks) covering all pairs {a,b}, a in I, b in T = A - S;
    S = last j events.  Returns (#systems, any block meets S and T, any event of T with a free slot)."""
    A=10; T=range(A-j); I=range(i); pairs=[(a,b) for a in I for b in T if b>a]; res=[0,False,False]; seen=set()
    def rec(blocks,deg,cov):
        p=next((q for q in pairs if q not in cov),None)
        if p is None:
            key=tuple(sorted(blocks))
            if key in seen: return
            seen.add(key); res[0]+=1
            res[1]|=any(b[-1]>=A-j and b[0]<A-j for b in blocks); res[2]|=any(deg[t]<3 for t in T); return
        for b in [p]+[tuple(sorted(p+(q,))) for q in range(A) if q not in p]:
            if all(deg[v]<3 for v in b):
                d=list(deg)
                for v in b: d[v]+=1
                rec(blocks+[b],d,cov|set(itertools.combinations(b,2)))
    rec([],[0]*A,frozenset()); return tuple(res)
print("(1) (j,i): (#labelled block systems, some block meets S and T, some event of T has a free slot):",{(j,i):dfs3(i,j) for j,i in ((2,5),(3,5),(3,6),(3,7))},flush=True)
# (2)
sols=set()
def rec(blocks,deg,cov):
    free=[p for p in itertools.combinations(range(6),2) if p not in cov]
    if not free: sols.add((tuple(sorted(blocks)),tuple(deg))); return
    p=free[0]
    for b in [p]+[tuple(sorted(p+(q,))) for q in range(6) if q not in p]:
        if all(deg[v]<3 for v in b):
            d=list(deg)
            for v in b: d[v]+=1
            rec(blocks+[b],d,cov|set(itertools.combinations(b,2)))
rec([],[0]*6,frozenset())
types={}
for bl,deg in sols:
    n3=sum(len(b)==3 for b in bl); two=[b for b in bl if len(b)==2]; types.setdefault((n3,len(two),tuple(sorted(deg))),[]).append(len({v for b in two for v in b})==2*len(two))
print("(2) minimal covering block systems (labelled):",{k:(len(v),"2-blocks disjoint: %s"%all(v)) for k,v in types.items()},flush=True)
# (3)
def ldl_psd(M):
    n=len(M); M=[r[:] for r in M]
    for k in range(n):
        if M[k][k]<0: return False
        if M[k][k]==0:
            if any(M[k][l]!=0 for l in range(k,n)): return False
            continue
        for r in range(k+1,n):
            f=M[r][k]/M[k][k]
            for c in range(k,n): M[r][c]-=f*M[k][c]
    return True
Pk=[(0,1),(2,3),(4,5)]
x2=F(3,32)      # alpha: K = x * Kint, Kint rows: 1 on T - P_k ; 2/3 on T
Ka=[[F(0) if t in Pk[k] else F(1) for t in range(6)] for k in range(3)]+[[F(2,3)]*6]
Gm=[[x2*sum(a*b for a,b in zip(r,s)) for s in Ka] for r in Ka]
print("(3) alpha: 1 - K K^T >= 0:",ldl_psd([[F(int(r==c))-Gm[r][c] for c in range(4)] for r in range(4)]),end=" ")
tot=2*sum(map(sum,Ka)); rows=[sum(r) for r in Ka]+[sum(r[t] for r in Ka) for t in range(6)]; co=(tot-2*max(rows))/12
print("bound = %s * x, squared = %s > (7/12)^2 = %s: %s"%(co,co*co*x2,F(49,144),co*co*x2>F(49,144)))
Kb=[[F(29,50) if t in Pk[2] else F(0) for t in range(6)],[F(3,10) if t not in Pk[2] else F(0) for t in range(6)],[F(1,5)]*6,[F(1,5)]*6]
Gm=[[sum(a*b for a,b in zip(r,s)) for s in Kb] for r in Kb]
tot=2*sum(map(sum,Kb)); rows=[sum(r) for r in Kb]+[sum(r[t] for r in Kb) for t in range(6)]
print("    beta: 1 - K K^T >= 0:",ldl_psd([[F(int(r==c))-Gm[r][c] for c in range(4)] for r in range(4)]),"bound",(tot-2*max(rows))/12,">",F(7,12),(tot-2*max(rows))/12>F(7,12),flush=True)
# (4)
from scipy.optimize import linprog
rng=np.random.default_rng(11)
def conn(M):
    seen={0}; st=[0]
    while st:
        a=st.pop()
        for x in np.nonzero(M[a])[0]:
            for b in np.nonzero(M[:,x])[0]:
                if b not in seen: seen.add(b); st.append(b)
    return len(seen)==10
def lp(D,c):
    ed=[(a,b) for a in range(10) for b in range(a) if D[a,b]]; Am=np.zeros((10,len(ed)))
    for k,(a,b) in enumerate(ed): Am[a,k]=Am[b,k]=1
    return -linprog(-2*np.ones(len(ed)),A_ub=Am,b_ub=c).fun
lo=9; lo5=9; n=n5=0; T5=0; exc=0
while n<500 or n5<120:
    nx=int(rng.integers(10,13)); M=np.zeros((10,nx),int)
    cells=[(a,x) for a in range(10) for x in range(nx)]; rng.shuffle(cells); lim=3 if n5>=120 or rng.random()<.5 else 2
    for a,x in cells:
        if M[a].sum()<lim and M[:,x].sum()<3: M[a,x]=1
    for _ in range(int(rng.integers(0,5))): M[rng.integers(10),rng.integers(nx)]=0
    if (M.sum(0)==0).any() or (M.sum(1)==0).any() or not conn(M): continue
    D=(M@M.T==0); load=max(sum(M[:,x].sum()-1 for x in np.nonzero(M[a])[0]) for a in range(10))
    for c in (1/9-rng.dirichlet(np.ones(10)*rng.choice([.05,.5,5]))/9, 1/9-np.eye(10)[rng.integers(10)]/9):
        v=.75*lp(D,np.maximum(c,0))
        if load<=4: lo5=min(lo5,v); n5+=1
        lo=min(lo,v); n+=1
print("(4) %d random (support, c): min (3/4) max sum w = %.4f (7/12 = %.4f); %d with load <= 4: min %.4f (claimed 3/4)"%(n,lo,7/12,n5,lo5))
