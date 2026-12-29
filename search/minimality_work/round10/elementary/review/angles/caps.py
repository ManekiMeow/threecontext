"""Exact check of the caps a/b on t=10p used in coupled.py:96 and pencil.py:90,94 (table cap10 of witness.py, which is identical to the coefficients of the stored rows by symbolic.py).
Fact 5: 1/p >= 1/x+1/y+1/z with x,y the masses of the two neighbourhoods, z=1-x-y>0, (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9.
h=1/(1/x+1/y+1/z) is concave and homogeneous of degree one, so for any positive point v0: h(v) <= sum_k (h(v0)/v0_k)^2 v_k (tangent plane). The right side is linear in v;
its maximum over the polygon is attained at a vertex. All numbers are fractions. (1,b): fact 4 gives p<=1/25, t<=2/5; for b=9 the tangent bound gives 80/297."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from fractions import Fraction as F
from witness import cap10
h=lambda v:1/sum(1/x for x in v)
def verts(a,b):
    x0,x1,y0,y1=F(a-1,9),F(a,9),F(b-1,9),F(b,9); P=[(x,y) for x in (x0,x1) for y in (y0,y1) if x+y<=1]
    for x in (x0,x1):
        if y0<=1-x<=y1: P.append((x,1-x))
    for y in (y0,y1):
        if x0<=1-y<=x1: P.append((1-y,y))
    return [(x,y,1-x-y) for x,y in set(P)]
def best(a,b):
    """maximum of h over the polygon: by symmetric reasoning one of finitely many candidates (each of x, y free or at an end of its interval)"""
    c=[]; X=[F(a-1,9),F(a,9)]; Y=[F(b-1,9),F(b,9)]
    c.append((F(1,3),F(1,3)))
    for x in X: c+= [(x,(1-x)/2)]+[(x,y) for y in Y]
    for y in Y: c.append(((1-y)/2,y))
    c=[(x,y,1-x-y) for x,y in c if X[0]<=x<=X[1] and Y[0]<=y<=Y[1] and x>0 and y>0 and 1-x-y>0]
    return max(c,key=h)
ok=True
for a in range(1,10):
    for b in range(a,11-a):
        if (a,b)==(1,1): continue
        n,m=cap10((a,b)); v=best(a,b); T=max(sum((h(v)/v[k])**2*w[k] for k in range(3)) for w in verts(a,b)); exact=10*h(v); good=T==h(v) and exact<=F(n,m) or (a==1 and F(n,m)>=min(F(2,5),10*T)); ok&=good
        print((a,b),'cap',F(n,m),'maximum of 10h',exact,'at',tuple(map(str,v)),'tangent bound',10*T,'OK' if good else 'WRONG','' if exact==F(n,m) else '(fact 4)' if F(n,m)==F(2,5) else '(cap is weaker)')
print('all caps valid' if ok else 'SOME CAP IS WRONG')
