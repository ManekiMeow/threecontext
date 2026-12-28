"""Context sizes and dimension: the numbers of the proofs, exactly; random tests of the trace inequality; H33 as an exact example with 33 events in dimension 20."""
from fractions import Fraction as Q; import numpy as np, itertools, sympy as sp
# 1. trace inequality 8 Re tr(ABC) >= rk A + rk B + rk C - 2D: the two-dimensional block
t=sp.symbols('t',positive=True); T=sp.Matrix([[t**2,t*sp.sqrt(1-t**2)/2],[t*sp.sqrt(1-t**2)/2,0]])      # (BC+CB)/2 for B=|e1><e1|, C=|v><v|, v=(t,sqrt(1-t^2))
b=sp.Matrix([1,0]); v=sp.Matrix([t,sp.sqrt(1-t**2)]); B=b*b.T; C=v*v.T; assert sp.simplify((B*C+C*B)/2-T)==sp.zeros(2)
x=sp.symbols('x'); cp=sp.expand(sp.simplify((x*sp.eye(2)-(8*T-sp.eye(2))).det())); assert sp.expand(cp-sp.expand((x-(4*t**2+4*t-1))*(x-(4*t**2-4*t-1))))==0
assert sp.expand((4*t**2-4*t-1)+2-(2*t-1)**2)==0 and sp.expand((4*t**2-4*t-1)+(4*t**2+4*t-1)+2-8*t**2)==0; print('block eigenvalues of 8T-1: 4t^2+-4t-1; lambda_- + 2 = (2t-1)^2, sum + 2 = 8t^2')
for bb,cc in itertools.product((0,1),repeat=2): assert min(0,8*bb*cc-1)>=bb+cc-2
rng=np.random.default_rng(0); low=9
def proj(D,r,c): z=rng.normal(size=(D,r))+(1j*rng.normal(size=(D,r)) if c else 0); q,_=np.linalg.qr(z); return q@q.conj().T
for _ in range(4000):
    D=int(rng.integers(1,8)); r=[int(rng.integers(0,D+1)) for _ in range(3)]; P=[proj(D,k,rng.random()<.5) if k else np.zeros((D,D)) for k in r]
    if rng.random()<.5 and D>1:       # the best third projection for two given ones
        w,U=np.linalg.eigh(4*(P[0]@P[1]+P[1]@P[0])-np.eye(D)); k=int((w<0).sum()); P[2]=U[:,:k]@U[:,:k].conj().T; r[2]=k
    low=min(low,8*np.trace(P[0]@P[1]@P[2]).real-(sum(r)-2*D))
print('trace inequality on 4000 random triples: smallest slack %.4f'%low); assert low>-1e-9
# 2. counting
print('largest number of events 2d-7 for d=18,19,20:',[2*d-7 for d in (18,19,20)])
sizes=[s for s in itertools.product(range(9,14),repeat=3) if s==tuple(sorted(s)) and sum(s)<=32 and not (s[0]==9 and s[1]<12)]; print('context sizes with at most 32 events:',sizes)
sect=[(x,y,2-x-y) for x in range(3) for y in range(3-x)]; print('31 events in dimension 19, context sizes 9+x+y, 9+x+z, 9+y+z:',sorted({tuple(sorted((9+x+y,9+x+z,9+y+z))) for x,y,z in sect}))
# a set of k events of a 10-event context with probability 1/3: deficit (k-3)/9 between 0 and the total 1/9
print('k with 0 <= (k-3)/9 <= 1/9:',[k for k in range(1,11) if 0<=Q(k-3,9)<=Q(1,9)])
# two events of probability 1/9 in one context: classes both 1/12, one 1/4, other 1/4, none 5/12 in any other context
need=[-(-(q*9).numerator//(q*9).denominator) for q in (Q(1,12),Q(1,4),Q(1,4),Q(5,12))]; print('events needed in the classes',need,'sum',sum(need)); assert sum(need)==11
# nine events: every other event sees three of them, each of the 36 pairs is covered
print('nine events: at least',Q(36,3),'events in each other context; dimension at least 17+3 =',20)
# 3. H33 exactly
pts=[(x,y) for x in range(3) for y in range(3)]; lines=[]
for d in [(1,0),(0,1),(1,1),(1,2)]:
    for p in pts:
        l=frozenset(((p[0]+k*d[0])%3,(p[1]+k*d[1])%3) for k in range(3))
        if (d,l) not in lines: lines.append((d,l))
n=33; F=[[Q(0)]*n for _ in range(n)]; L=lambda j:lines[(j-9)%12]
for i in range(9): F[i][i]=Q(1,9)
for i in range(9,33): F[i][i]=Q(1,12)
for i in range(9):
    for j in range(9,33):
        if pts[i] in L(j)[1]: F[i][j]=F[j][i]=Q(1,36)
for b_ in range(9,21):
    for c_ in range(21,33):
        if L(b_)[0]==L(c_)[0] and L(b_)[1]!=L(c_)[1]: F[b_][c_]=F[c_][b_]=Q(1,24)
ctx=[range(9),range(9,21),range(21,33)]; assert all(sum(F[i][j] for j in X)==F[i][i] for i in range(n) for X in ctx) and all(sum(F[i][i] for i in X)==1 for X in ctx)
assert not any(F[a][b_] and F[b_][c_] and F[a][c_] for a in ctx[0] for b_ in ctx[1] for c_ in ctx[2])
A=[r[:] for r in F]; rank=0; todo=list(range(n))      # LDL^T with zero pivots
while todo:
    k=next((k for k in todo if A[k][k]!=0),None)
    if k is None: assert all(A[i][j]==0 for i in todo for j in todo); break
    assert A[k][k]>0; rank+=1; todo.remove(k)
    for i in todo:
        f=A[i][k]/A[k][k]
        if f:
            for j in range(n): A[i][j]-=f*A[k][j]
print('H33: 33 events, positive semidefinite, no triangle, exact rank (dimension)',rank); assert rank==20
