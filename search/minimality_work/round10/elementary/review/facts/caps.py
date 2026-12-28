"""Degree caps: exact maximum of H(x,y)=1/(1/x+1/y+1/(1-x-y)) for (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9, x+y<1, for all degree classes a<=b, a+b<=10, and comparison with elem.cap.
Proof of every value: for weights l,m,n >= 0 with l+m+n=1 one has p <= l^2 x + m^2 y + n^2 (1-x-y) (Cauchy-Schwarz with l v1 + m v2 - n v3), a linear function of (x,y),
whose maximum over the box is attained at a corner. With the weights printed here the maximum over the box equals H at the maximizer, so both sides agree."""
import sys,os
sys.path[:0]=['/tmp/claude-0/s/787916103361/scratchpad/review/facts']
from exact import Fr
def H(x,y): z=1-x-y; return 1/(1/x+1/y+1/z)
def best(a,b):
    """maximizer by the optimality conditions: H is concave, so it suffices to check the unconstrained point, the edges and the corners"""
    X=[max(Fr(a-1,9),Fr(0)),Fr(a,9)]; Y=[max(Fr(b-1,9),Fr(0)),Fr(b,9)]; c=[]
    inside=lambda x,y:X[0]<=x<=X[1] and Y[0]<=y<=Y[1] and x>0 and y>0 and x+y<1
    c.append((Fr(1,3),Fr(1,3)))
    for x in X: c.append((x,(1-x)/2))
    for y in Y: c.append(((1-y)/2,y))
    for x in X:
        for y in Y: c.append((x,y))
    c=[q for q in c if inside(*q)]; return max((H(x,y),x,y) for x,y in c)
def weights(x,y): z=1-x-y; s=1/x+1/y+1/z; return 1/x/s,1/y/s,1/z/s
def table():
    out={}
    for a in range(1,10):
        for b in range(a,11-a):
            h,x,y=best(a,b); l,m,n=weights(x,y); lin=lambda u,v:l*l*u+m*m*v+n*n*(1-u-v)
            U=[Fr(a-1,9),Fr(a,9)]; V=[Fr(b-1,9),Fr(b,9)]
            M=max(lin(u,v) for u in U for v in V)          # the linear bound holds on the whole box
            assert M==h,(a,b,M,h)
            out[a,b]=(10*h,x,y,(l,m,n))
    return out
if __name__=='__main__':
    os.environ.setdefault('DEGREE30','/tmp/claude-0/s/787916103361/scratchpad/astra2/search/degree30'); sys.dont_write_bytecode=True
    sys.path[:0]=['/home/user/threecontext/search/minimality_work/round10/elementary']; import elem
    T=table(); leaf=Fr(2,5)
    for (a,b),(v,x,y,w) in T.items():
        use=min(v,leaf) if a==1 else v; n,d=elem.cap((a,b)); n2,d2=elem.cap((b,a)); assert (n,d)==(n2,d2)
        print((a,b),'exact maximum of 10p from the box:',v,' at 9x,9y,9z =',9*x,9*y,9*(1-x-y),' weights',*w,' | cap used',Fr(n,d),'equal' if Fr(n,d)==use else 'LARGER (weaker, fine)' if Fr(n,d)>use else 'TOO SMALL')
        assert Fr(n,d)>=use
    print(len(T),'classes with a<=b; caps used are never smaller than the proved bounds')
