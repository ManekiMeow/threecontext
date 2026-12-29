"""Exact upper bounds for 10 p of an event with a neighbours in one and b in the other context (fact 5), each with a certificate that can be checked by hand.
G(x,y)=1/(1/x+1/y+1/z), z=1-x-y.  For all real s+t+u=1:  G <= x s^2 + y t^2 + z u^2  (Cauchy: 1=(s+t+u)^2 <= (x s^2+y t^2+z u^2)(1/x+1/y+1/z)).
With s,t,u proportional to 1/x0,1/y0,1/z0 at the point (x0,y0,z0) the right side is linear in (x,y), so its maximum over the box
(a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9 is attained at a corner; at (x0,y0) both sides agree, so the bound is the maximum."""
from fractions import Fraction as Q
def G(x,y): z=1-x-y; return 1/(1/x+1/y+1/z)
def bound(a,b,x0,y0):
    z0=1-x0-y0; w=[1/x0,1/y0,1/z0]; s,t,u=[k/sum(w) for k in w]
    return u*u+max(x*(s*s-u*u) for x in (Q(a-1,9),Q(a,9)))+max(y*(t*t-u*u) for y in (Q(b-1,9),Q(b,9)))
def best(a,b):
    """maximiser: one of finitely many candidates (coordinates at an end of their interval, or the free ones equal)"""
    I=lambda k:[Q(k-1,9),Q(k,9)]; X=set(I(a)); Y=set(I(b)); P={(x,y) for x in X for y in Y}|{(x,(1-x)/2) for x in X}|{((1-y)/2,y) for y in Y}|{(Q(1,3),Q(1,3))}
    P=[(x,y) for x,y in P if x>0 and y>0 and x+y<1 and I(a)[0]<=x<=I(a)[1] and I(b)[0]<=y<=I(b)[1]]; x,y=max(P,key=lambda p:G(*p)); v=G(x,y); assert bound(a,b,x,y)==v,(a,b,x,y); return x,y,v
CAP={}; WHERE={}
for a in range(1,10):
    for b in range(a,11-a):
        if (a,b)==(1,1): continue
        if a==1 and b<9: CAP[a,b]=Q(2,5); WHERE[a,b]='fact 4: p<=1/25'; continue
        x,y,v=best(a,b); WHERE[a,b]=(x,y,1-x-y); CAP[a,b]=10*v if v<Q(1,9) else None
if __name__=='__main__':
    import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
    for k in CAP: print(k,'10p <=',CAP[k] if CAP[k] is not None else '10/9 (nothing beyond fact 1)','at x,y,z =',WHERE[k] if isinstance(WHERE[k],str) else tuple(map(str,WHERE[k])))
    import bench                                                     # only for the comparison with the function of the authors
    for d in CAP:
        n,m=bench.elem.cap(d); mine=CAP[d] if CAP[d] is not None else Q(10,9); assert Q(n,m)==mine and bench.elem.cap(d[::-1])==(n,m),(d,n,m,mine)
    print('elem.cap agrees for all',len(CAP),'unordered classes')
    # the tangents of fact 4, phi(c)=c(1-9c)/(1-5c)=9c/5+4/25-(4/25)/(1-5c), concave for c<1/5
    phi=lambda c:c*(1-9*c)/(1-5*c); dphi=lambda c:(1-3*c)*(1-15*c)/(1-5*c)**2
    assert all(phi(c)==Q(9,5)*c+Q(4,25)-Q(4,25)/(1-5*c) and dphi(c)==Q(9,5)-Q(4,5)/(1-5*c)**2 for c in (Q(k,97) for k in range(1,12)))
    for c in (Q(1,9),Q(4,45)): print('tangent at',c,': p_x <=',phi(c)-dphi(c)*c,'+ (',dphi(c),') p_y')
    print('maximum of phi: at 1/15, value',phi(Q(1,15)),dphi(Q(1,15)))
    # deficits of events with one or two neighbours in a context
    h=lambda x:x*(1-x)/(1+3*x); print('degree 2: p <= h(2/9) =',h(Q(2,9)),'1-9p >=',1-9*h(Q(2,9)),'; degree 1: 1-9/25 =',1-Q(9,25))
