"""exact re-derivation of the numbers cap(d) used in the rows: 10 p_i <= num/den for an event with a, b neighbours in the two other contexts.
1/p >= 1/x+1/y+1/z with x+y+z=1, (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9.  By Cauchy 1/x+1/y+1/z >= (A+B+C)^2/(A^2x+B^2y+C^2z), so p <= (A^2x+B^2y+C^2z)/(A+B+C)^2 for all A,B,C>0, a linear function,
whose maximum over the polygon is at a vertex.  A,B,C proportional to 1/x,1/y,1/z at the maximal point (x0,y0,z0) give the exact maximum."""
from fractions import Fraction as Q; from witness import capn
def vertices(a,b):
    lines=[(1,0,Q(a-1,9)),(1,0,Q(a,9)),(0,1,Q(b-1,9)),(0,1,Q(b,9)),(1,1,Q(1))]; out=set()
    for i in range(5):
        for j in range(i):
            (p,q,r),(s,t,u)=lines[i],lines[j]; D=p*t-q*s
            if D: x,y=(r*t-q*u)/D,(p*u-r*s)/D; out|={(x,y)} if Q(a-1,9)<=x<=Q(a,9) and Q(b-1,9)<=y<=Q(b,9) and x+y<=1 else set()
    return out
def best(a,b):
    """maximal point: the harmonic expression is concave and symmetric; clip the equal distribution step by step"""
    cand=[]; ends=lambda k:(Q(k-1,9),Q(k,9))
    for x in ends(a)+(None,):
        for y in ends(b)+(None,):
            if x is None and y is None: x_,y_=Q(1,3),Q(1,3)
            elif x is None: x_,y_=(1-y)/2,y
            elif y is None: x_,y_=x,(1-x)/2
            else: x_,y_=x,y
            if Q(a-1,9)<=x_<=Q(a,9) and Q(b-1,9)<=y_<=Q(b,9) and x_>0 and y_>0 and x_+y_<1: cand.append((1/(1/x_+1/y_+1/(1-x_-y_)),x_,y_))
    return max(cand)
n=0
for a in range(1,10):
    for b in range(max(a,2),11-a):
        v,x,y=best(a,b); z=1-x-y; A,B,C=1/x,1/y,1/z; top=max((A*A*s+B*B*t+C*C*(1-s-t))/(A+B+C)**2 for s,t in vertices(a,b)); assert top==v,(a,b,top,v); c=Q(*capn((a,b))); exact=10*v
        if a==1: print((a,b),'value of the sector bound 10p <=',exact,'used:',c,'(fact 4 for a leaf)' if c<exact else '(sector bound)'); assert c==Q(2,5) or c==exact; continue
        assert exact<=c and (exact==c or c==Q(10,9)),(a,b,exact,c); n+=1
print('classes without a leaf: the table equals the exact maximum, or 10/9 (fact 1), in',n,'cases')
