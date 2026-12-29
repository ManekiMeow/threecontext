"""Own exact check of the two inequalities of fact 3 as they are used in rows 75 and 93.
(a) No path i-B-C-j  =>  p_i+p_j < 8/45.  Vectors 0 psi, 1 f_i, 2 f_j, 3 P_B f_i, 4 P_C f_i, 5 P_B f_j, 6 P_C f_j with real Gram matrix G>=0, G00=1.
    Relations that every realization satisfies are written down here from their meaning; the multipliers (read from cert_path.json) give a matrix Q with
    <Q,G> = 8/45 - p_i - p_j; Q positive definite and G nonzero prove the claim."""
from fractions import Fraction as Q; import json
lam=[Q(x) for x in json.load(open('/home/user/threecontext/search/minimality_work/round6/d19/cert_path.json'))]
E=lambda *t:{(min(i,j),max(i,j)):c for i,j,c in t}
R=[E((0,1,1),(1,1,-1)),E((0,2,1),(2,2,-1)),              # <psi|f>=|f|^2
   E((1,2,1)),                                             # f_i, f_j orthogonal
   E((0,3,1),(1,1,-1)),E((0,4,1),(1,1,-1)),E((0,5,1),(2,2,-1)),E((0,6,1),(2,2,-1)),      # <psi|P f>=<psi|f>
   E((1,3,1),(3,3,-1)),E((1,4,1),(4,4,-1)),E((2,5,1),(5,5,-1)),E((2,6,1),(6,6,-1)),      # <f|P f>=|P f|^2
   E((1,5,1),(2,3,-1)),E((3,5,1),(2,3,-1)),E((1,6,1),(2,4,-1)),E((4,6,1),(2,4,-1)),      # <f_i|P f_j>=<P f_i|f_j>=<P f_i|P f_j>
   E((3,4,1)),E((5,6,1)),                                  # <P_B f|P_C f>: sum over triangles
   E((3,6,1))]                                             # <P_B f_i|P_C f_j>: sum over paths i-B-C-j, none by assumption
M=[[Q(0)]*7 for _ in range(7)]; M[0][0]=Q(8,45); M[1][1]-=1; M[2][2]-=1
for l,r in zip(lam,R):
    for (i,j),c in r.items():
        if i==j: M[i][i]-=l*c
        else: M[i][j]-=l*c/2; M[j][i]-=l*c/2
def det(A):
    A=[r[:] for r in A]; n=len(A); d=Q(1)
    for k in range(n):
        p=next((i for i in range(k,n) if A[i][k]),None)
        if p is None: return Q(0)
        if p!=k: A[k],A[p]=A[p],A[k]; d=-d
        d*=A[k][k]
        for i in range(k+1,n):
            f=A[i][k]/A[k][k]; A[i]=[x-f*y for x,y in zip(A[i],A[k])]
    return d
minors=[det([r[:k] for r in M[:k]]) for k in range(1,8)]
assert len(lam)==len(R)==18 and all(m>0 for m in minors); print('leading principal minors positive:',[float(m) for m in minors])
# the relations hold and <Q,G> has the stated value on a formal configuration with a path-free ordered pair
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *; from witness import planted,wide
n=0; worst=0
for k in range(6):
    c=wide(planted('planted.txt',k),k); a=c.adj
    for A in range(3):
        for i in c.ctx[A]:
            for j in c.ctx[A]:
                for B in range(3):
                    if i==j or B==A or (a[i,c.ctx[B]]&~a[j,c.ctx[B]]).any(): continue         # N_B(i) inside N_B(j)
                    C=3-A-B; V=np.array([c.psi,c.I[i],c.I[j],c.P[B]@c.I[i],c.P[C]@c.I[i],c.P[B]@c.I[j],c.P[C]@c.I[j]]); g=np.real(V.conj()@c.F@V.T); n+=1
                    worst=max([worst,abs(sum(float(M[x][y])*g[x,y] for x in range(7) for y in range(7))-(8/45-c.p[i]-c.p[j]))]+[abs(sum(cc*g[x,y] for (x,y),cc in r.items())) for r in R])
print('nested pairs tested',n,'largest deviation of a relation or of <Q,G> - (8/45-p_i-p_j): %.1e'%worst)
