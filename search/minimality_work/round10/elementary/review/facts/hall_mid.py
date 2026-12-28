"""Note 32 (sets of 4, 5, 6 events): the numbers exactly, the identity (2) on formal configurations, and the inequality (3) on genuine realizations."""
import numpy as np, itertools; from fractions import Fraction as Q; from real import *
class Cfg:
    def __init__(s,ctx,F): s.ctx=ctx; s.F=np.array(F,complex); s.p=np.real(np.diag(s.F)); s.n=len(s.p); s.psi=np.zeros(s.n,complex); s.psi[ctx[0]]=1
    def proj(s,X,v): o=np.zeros(s.n,complex); w=s.F[X]@v; o[X]=w/s.p[X]; return o
    def ip(s,u,v): return 9*np.real(np.vdot(u,s.F@v))
# --- exact numbers
kap=lambda m,a:min(((m-(1+a)*k)**2/(m*k),k) for k in range(1,m+1))
print('kappa (m=5,a=1)',kap(5,Q(1)),' (m=4,a=3/4)',kap(4,Q(3,4)),' (m=6,a=4/3)',kap(6,Q(4,3)))
assert kap(5,Q(1))[0]==Q(1,15) and kap(4,Q(3,4))==(Q(1,32),2) and kap(6,Q(4,3))==(Q(1,18),3)
def coeff(m,a,b):
    """0 <= const + cd*d + cu*u after replacing -s^2/9 by (b^2-2bs)/9"""
    k=kap(m,a)[0]; return 9*a*a+b*b/9, 2*a-2-k-2*b/9, m+1-6*a-2*b/9
c4,c6=coeff(4,Q(3,4),Q(27,4)),coeff(6,Q(4,3),Q(45,4)); print('m=4:',c4,' m=6:',c6); assert c4==(Q(81,8),-Q(65,32),-1) and c6==(Q(481,16),-Q(17,9),-Q(7,2))
# m=6 is applied to d'=9-u, u'=9-d
const=2*c4[0]+c6[0]+9*c6[1]+9*c6[2]; cd=2*c4[1]-c6[2]; cu=2*c4[2]-c6[1]; print('2*(m=4)+(m=6): 0 <=',const,'+',cd,'d +',cu,'u;  at d=u=3:',const+3*cd+3*cu); assert (const,cd,cu)==(Q(29,16),-Q(9,16),-Q(1,9)) and const+3*cd+3*cu==-Q(5,24)
c5=coeff(5,Q(1),Q(0)); print('m=5, a=1: 0 <= 9 -',kap(5,Q(1))[0],'d - s^2/9'); assert c5[0]==9 and c5[2]==0
# --- vectors
rng=np.random.default_rng(3); err=0; low=1e9; n=0; low1=1e9; lowb=1e9; tight=0
for tr in range(60):
    R=blow(h33(),int(rng.integers(1,4)),rng); perm=list(rng.permutation(3)); c=Cfg([R[0][k] for k in perm],R[1]); A,B,C=c.ctx; S=abs(c.F)>1e-12
    for rep in range(6):
        D=list(rng.choice(C,int(rng.integers(1,min(7,len(C)))),replace=False)); U=sorted({b for b in B for j in D if S[b,j]}); rest=[b for b in B if b not in U]; U+=list(rng.choice(rest,int(rng.integers(0,min(3,len(rest))+1)),replace=False)) if rest else []
        m=len(U); I=np.eye(c.n,dtype=complex); X=I[D].sum(0); Y=I[U].sum(0); d,u=c.ip(X,X),c.ip(Y,Y); s=d+u; cc=c.ip(c.proj(A,X),c.proj(A,Y)); low1=min(low1,4*cc-(s*s/9-(u-d)))
        V={i:2*(c.proj(A,I[i])+c.proj(C,I[i]))-I[i] for i in U}
        err=max(err,max(abs(c.ip(V[i],V[i])-c.ip(I[i],I[i])) for i in U),max(abs(c.ip(V[i],c.psi)-3*c.ip(I[i],I[i])) for i in U),abs(sum(c.ip(V[i],X) for i in U)-d-2*cc),abs(c.ip(X,Y)-d))
        for a in (.5,.75,1,4/3,1.5,2.,rng.uniform(-1,3)):
            Z={i:V[i]-(X+a*c.psi)/m for i in U}; L=m*sum(c.ip(z,z) for z in Z.values()); err=max(err,abs(L-(9*a*a+(2*a-1)*d+(m-6*a)*u-4*cc)))
            k={j:sum(S[i,j] for i in U) for j in D}; char=sum(c.ip(I[j],I[j])*(m-(1+a)*k[j])**2/(m*k[j]) for j in D); lowb=min(lowb,L-char); kp=min((m-(1+a)*q)**2/(m*q) for q in range(1,m+1)); v=9*a*a+(2*a-2-kp)*d+(m+1-6*a)*u-s*s/9; low=min(low,v); n+=1
print('genuine realizations:',n,'cases; largest error of the identities %.1e; smallest slack of (1) %.4f, of the Bessel step %.4f, of (3) %.4f'%(err,low1,lowb,low)); assert err<1e-10 and min(low,low1,lowb)>-1e-9
