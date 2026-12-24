# Combinatorial check: for every disjoint union U* of complete bipartite graphs K(p_i,q_i) (p_i<=q_i) on <= 10
# vertices, bound(U*) = (17|U*| + 64 Delta)/81 with Delta = max_i q_i (max degree).  Report the patterns with
# bound >= 9 and |U*| >= 10 (i.e. not settled by Phi < |U*| <= 9), and the global max of the bound.
from fractions import Fraction as Fr
def blocks_list(maxev=10):
    res=[]; cand=[(p,q) for p in range(1,10) for q in range(p,10) if p+q<=maxev]
    def rec(start,used,cur):
        if cur: res.append(list(cur))
        for i in range(start,len(cand)):
            p,q=cand[i]
            if used+p+q<=maxev: cur.append((p,q)); rec(i,used+p+q,cur); cur.pop()
    rec(0,0,[]); return res
mx=(Fr(0),None); bad=[]
for b in blocks_list():
    U=sum(p*q for p,q in b); D=max(q for p,q in b)
    bd=Fr(17*U+64*D,81)
    if bd>mx[0]: mx=(bd,b)
    if bd>=9 and U>=10: bad.append((b,U,D,float(bd)))
print("max bound:",mx[0],float(mx[0]),"at",mx[1])
print("patterns with bound>=9 and |U*|>=10:",bad)
