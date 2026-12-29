"""Prints the table of section 6 of REPORT.md (degree caps) and checks each line exactly:
p <= l^2 x + m^2 y + n^2 z with l+m+n=1, x+y+z=1, (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9; the right-hand side is linear in (x,y), its maximum over the box is attained at a corner."""
from fractions import Fraction as Q
W={(1,9):(16,1,16),(2,2):(5,5,2),(2,3):(6,4,3),(2,4):(7,4,4),(2,5):(6,3,4),(2,6):(5,2,5),(2,7):(4,1,4),(2,8):(7,1,7),(3,3):(1,1,1),(3,4):(1,1,1),(3,5):(8,5,8),(3,6):(5,2,5),(3,7):(3,1,6),(4,4):(1,1,1),(4,5):(4,3,6),(4,6):(5,3,15),(5,5):(1,1,4)}
USED={(1,9):Q(80,297),(2,2):Q(25,27),(2,3):Q(40,39),(2,4):Q(28,27),(2,5):Q(40,39),(2,6):Q(25,27),(2,7):Q(20,27),(2,8):Q(14,27),(3,5):Q(200,189),(3,6):Q(25,27),(3,7):Q(2,3),(4,5):Q(40,39),(4,6):Q(50,69),(5,5):Q(20,27)}
def bound(a,b,w):
    s=sum(w); l,m,n=[Q(x,s) for x in w]; box=[(Q(i,9),Q(j,9)) for i in (a-1,a) for j in (b-1,b)]
    f=lambda x,y:l*l*x+m*m*y+n*n*(1-x-y); return max((10*f(x,y),x,y) for x,y in box)
if __name__=='__main__':
    print('| degrees a, b | l : m : n | corner 9x, 9y, 9z | 10 p <= |'); print('|---|---|---|---|')
    for a in range(1,10):
        for b in range(a,11-a):
            if (a,b) not in W: assert a==1; continue
            v,x,y=bound(a,b,W[a,b]); assert v==USED.get((a,b),Q(10,9)),(a,b,v)
            s=sum(W[a,b]); l,m,n=[Q(t,s) for t in W[a,b]]; free=lambda c,lo,hi,val: '%s or %s'%(lo,hi) if c==0 else str(val)
            X=free(l-n,a-1,a,9*x); Y=free(m-n,b-1,b,9*y); print('| %d, %d | %d : %d : %d (/%d) | %s, %s, rest | %s |'%(a,b,*W[a,b],s,X,Y,v))
    # refined caps: degrees (2,b), one of the two neighbours is j
    for b,sl in ((2,Q(7,48)),(3,Q(27,169)),(4,Q(11,75)),(5,Q(20,169))):
        s=sum(W[2,b]); l,m,n=[Q(t,s) for t in W[2,b]]; v,x,y=bound(2,b,W[2,b]); assert x==Q(2,9) and l*l-n*n==sl
        print('| 2, %d | %s | %s |'%(b,v,sl))
    # degree at most two in one context
    print('largest cap with a<=2:',max(v for (a,b),v in USED.items() if a<=2),' 10-9*cap =',10-9*max(v for (a,b),v in USED.items() if a<=2))
