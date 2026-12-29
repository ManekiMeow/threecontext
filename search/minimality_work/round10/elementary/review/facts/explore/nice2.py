"""Exploration: simple parameters, now with the region 2e+v>=95/14, e>=2, e<=v<=3 (proved before the six-cycle is treated)."""
import itertools,sys
from fractions import Fraction as Q
import numpy as np
VERT=[(2,39/14),(2,3),(3,3),(95/42,95/42)]
def ev(A,B,X,Y,Z,n,a=5/3):
    kap=min((7-(1+a)*k)**2/(7*k) for k in range(1,8)); m=(n*X*Z-1)/B; de=n*Y*Z/m
    c0=9*a*a-36*a+18-9*kap+27*m*A*A+9*n; ce=(6*a-3)+m*(-2*B+6*A*B+3*B*B)+n*(X*X-2*X-2*X*Z); cv=(5-2*a+kap)+m*(1-6*A)+n*(Z*Z-2*Z); ct=m*(2*A*de+3*de*de)+n*(Y*Y-2*Y); g=max(-ct,0)
    return max(c0-3*g+(ce+g)*e+cv*v for e,v in VERT),m,de,g
def grid(lo,hi,dens): return sorted({Q(n,d) for d in dens for n in range(int(lo*d),int(hi*d)+2) if lo<=n/d<=hi})
if __name__=='__main__':
    dens=[int(s) for s in sys.argv[1].split(',')]; out=[]
    for al,be,x,y,z in itertools.product(grid(.17,.22,dens+[36,40]),grid(.25,.36,dens),grid(1.8,2.1,dens),grid(.2,.4,dens),grid(1.7,2.,dens)):
        w=ev(*map(float,(al,be,x,y,z)),1.); 
        if w[0]<-.004: out.append((sum(q.numerator*q.denominator for q in (al,be,x,y,z)),w[0],al,be,x,y,z)+w[1:])
    out.sort(); print(len(out))
    for o in out[:18]: print(o[0],'%.4f'%o[1],*map(str,o[2:7]),'m=%.4f delta=%.4f g=%.4f'%o[7:])
