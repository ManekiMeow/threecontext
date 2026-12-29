"""The algebra of the short proofs (facts 1, 3, 4), symbolically, and the facts themselves on genuine realizations (H33, random splittings; real.py)."""
import sympy as sp, numpy as np
s,c,m,p,a,x=sp.symbols('s c m p a x',positive=True); z=lambda e:sp.simplify(e)==0
# |E g|^2 with |g|=1, <g|u>=|u|^2, <g|w>=|w|^2, <u|w>=0, <psi|g>=<psi|u>=<psi|w>=s;  E g = u+w-g/2-(3/2)s psi
u2,w2=sp.symbols('u2 w2'); coef=dict(u=1,w=1,g=-sp.Rational(1,2),psi=-sp.Rational(3,2)*s); ip={('u','u'):u2,('w','w'):w2,('g','g'):1,('psi','psi'):1,('g','u'):u2,('g','w'):w2,('u','w'):0,('g','psi'):s,('psi','u'):s,('psi','w'):s}
n=sum(coef[i]*coef[j]*ip[tuple(sorted((i,j)))] for i in coef for j in coef); assert z(n-(1-9*s**2)/4); print('|E g|^2 = (1-9p)/4')
# rigid pair: <u|P|u'> = <u|u'>/4 on the eigenspace 1/2 of P+Q; <u|u'> = -1/9
assert sp.Rational(1,9)-sp.Rational(1,36)==sp.Rational(1,12)
# leaf
lhs=(1-3*c)**2+c*(1-9*c); assert z(lhs-(1-5*c)); phi=c*(1-9*c)/(1-5*c); assert z(sp.diff(phi,c)-(1-3*c)*(1-15*c)/(1-5*c)**2) and z(phi-(sp.Rational(9,5)*c+sp.Rational(4,25)-sp.Rational(4,25)/(1-5*c))) and z(sp.diff(phi,c,2)+8/(1-5*c)**3)
assert phi.subs(c,sp.Rational(1,15))==sp.Rational(1,25)
for c0,(A,B,C) in ((sp.Rational(1,9),(4,9,1)),(sp.Rational(4,45),(625,495,64))): tan=phi.subs(c,c0)+sp.diff(phi,c).subs(c,c0)*(c-c0); assert z(tan-(C-B*c)/sp.Integer(A)); print('tangent at',c0,': %d p_x + %d p_y <= %d'%(A,B,C))
# distance three: 9 p m <= (1-9p)(1-m)  <=>  9p+m <= 1
assert z((1-9*p)*(1-m)-9*p*m-(1-9*p-m))
print('algebra of facts 1, 3, 4 correct')
# facts on genuine realizations, any context sizes
from real import *
rng=np.random.default_rng(11); lo=dict(cap=9.,sector=9.,path=9.,far=9.,expansion=9.,deficit=9.); cnt=dict.fromkeys(lo,0)
for tr in range(40):
    R=blow(h33(),int(rng.integers(1,4)),rng); ctx,F=R; pr=np.real(np.diag(F)); S=np.abs(F)>1e-12; n=len(pr); inv=1/pr
    for X in range(3):
        Y,Z=[ctx[k] for k in range(3) if k!=X]; lo['cap']=min(lo['cap'],(1/9-pr).min()); cnt['cap']+=n
        lo['deficit']=min(lo['deficit'],-abs((1-9*pr[ctx[X]]).sum()-(len(ctx[X])-9))); cnt['deficit']+=1
        for i in ctx[X]:
            u=pr[Y][S[i,Y]].sum(); v=pr[Z][S[i,Z]].sum(); lo['sector']=min(lo['sector'],1/pr[i]-1/u-1/v-1/(1-u-v)); cnt['sector']+=1
            far=[j for j in ctx[X] if j!=i and not (S[i]&S[j])[Y+Z].any()]; lo['far']=min(lo['far'],1-9*pr[i]-pr[far].sum()); cnt['far']+=1
            for j in ctx[X]:
                if j>i:
                    for P,Q in ((Y,Z),(Z,Y)):
                        if not (S[np.ix_([i],P)].astype(int)@S[np.ix_(P,Q)].astype(int)@S[np.ix_(Q,[j])].astype(int)).any(): lo['path']=min(lo['path'],8/45-pr[i]-pr[j]); cnt['path']+=1
        for rep in range(40): D=rng.choice(ctx[X],int(rng.integers(1,len(ctx[X]))),replace=False); N=[y for y in Y if S[y,D].any()]; lo['expansion']=min(lo['expansion'],pr[N].sum()-pr[D].sum()); cnt['expansion']+=1
print('genuine realizations: smallest slack',{k:float('%.4g'%v) for k,v in lo.items()},'cases',cnt); assert min(lo.values())>-1e-9
