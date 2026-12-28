"""Exploration: simple rational parameters for the four-square proof.  Total as a function on 2<=e<=v<=3, 0<=t6<=1 must be negative at all vertices (c is eliminated exactly by the choice of m, f_6 by the choice of delta)."""
import itertools,time,sys
from fractions import Fraction as Q
import numpy as np
def fracs(lo,hi,D): return sorted({Q(n,d) for d in range(1,D+1) for n in range(int(lo*d),int(hi*d)+2) if lo<=n/d<=hi})
def total(a,al,be,n,x,y,z,g):
    kap=min((7-(1+a)*k)**2/(7*k) for k in range(1,8)); m=(n*x*z-1)/be; de=n*y*z/m
    C=(9*a*a-36*a+18-9*kap-3*g+27*m*al*al+9*n,(6*a-3)+g+m*(-2*be+6*al*be+3*be*be)+n*(x*x-2*x-2*x*z),(5-2*a+kap)+m*(1-6*al)+n*(z*z-2*z),g+m*(2*al*de+3*de*de)+n*(y*y-2*y)); return C,m,de
def worst(C): return max(C[0]+C[1]*e+C[2]*v+max(C[3],0) for e,v in ((2,2),(2,3),(3,3)))
if __name__=='__main__':
    a=5/3; D=int(sys.argv[1]); t0=time.time(); out=[]
    size=lambda q:q.numerator*q.denominator
    AL=fracs(.18,.21,40); BE=fracs(.28,.33,D); X=fracs(1.85,2.03,D); Z=fracs(1.76,1.95,D); Y=fracs(.24,.34,D); N=[Q(1)]
    print(len(AL),len(BE),len(X),len(Z),len(Y))
    y=np.array([float(q) for q in Y])
    for n in N:
        for al,be,x,z in itertools.product(AL,BE,X,Z):
            A,B,X_,Z_,nn=map(float,(al,be,x,z,n)); m=(nn*X_*Z_-1)/B; de=nn*y*Z_/m
            c0=-122/7+27*m*A*A+9*nn; ce=7+m*(-2*B+6*A*B+3*B*B)+nn*(X_*X_-2*X_-2*X_*Z_); cv=12/7+m*(1-6*A)+nn*(Z_*Z_-2*Z_); ct=m*(2*A*de+3*de*de)+nn*(y*y-2*y)
            g=np.maximum(-ct,0); base=np.stack([c0-3*g+(ce+g)*e+cv*v for e,v in ((2,2),(2,3),(3,3))]).max(0); i=int(base.argmin())
            if base[i]<-1e-3: out.append((size(al)+size(be)+size(x)+size(z)+size(Y[i]),float(base[i]),al,be,n,x,Y[i],z,float(m),float(g[i])))
        print(n,len(out),'%.0fs'%(time.time()-t0),flush=True)
    out.sort(); 
    for o in out[:25]: print(o[0],'%.4f'%o[1],*map(str,o[2:8]),'m=%.4f g=%.4f'%o[8:])
