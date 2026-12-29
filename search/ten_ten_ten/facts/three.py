"""Section 10.4 (three events with at most three neighbours): the proof by two squares, checked exactly, and its identities on genuine realizations.
Names: e, v, 6, E, V of this script are d, u, r, D, U of REPORT.md.
E = {0,1,2} rows of C, V = {3,4,5} columns of B with N_B(E) in V, 6 = a further row of C that sees K >= 1 columns of V.  Units [v,w] = 9 Re<v|w>, t = [f,f].
  X = f0+f1+f2, Y = f3+f4+f5, e=[X,X], v=[Y,Y], c=[PX,PY], V_j = 2(P+T)f_j - f_j, Q = (2P-1)Y, eps_j = -1 if 6 ~ j, +1 otherwise
  S1 = sum_j |V_j - (6/31)psi - (3/10)X - (eps_j/16) f_6|^2,   S2 = |psi - 2X - (10/33)f_6 - (11/6)Q|^2
  (K)  k = -122/7 + 7e + (12/7)v - 4c >= 0,   (O)  e + t_6 - 3 >= 0
  k + (4/21)(e+t_6-3) + (80/9) S1 + S2 = -9/961 + (67/3255) e - (65/2604) v - c6 t_6,  c6 > 0 : negative because e <= v."""
from fractions import Fraction as Q
from itertools import product
from matrices import Pattern,comb,lin
AL,BE,DE,XX,YY,ZZ,G,M1=Q(6,31),Q(3,10),Q(1,16),Q(2),Q(10,33),Q(11,6),Q(4,21),Q(80,9)
def formal():
    f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i); n=0; subs=[s for s in product((0,1),repeat=3) if any(s)]; worst=[]
    for E0,E1,E2,E6 in product(subs,repeat=4):
        edges=[(i,j+3) for i,row in ((0,E0),(1,E1),(2,E2),(6,E6)) for j in range(3) if row[j]]; p=Pattern({0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'},edges,(),(0,1,2)); K=sum(E6)
        X=comb(*[(1,f(i)) for i in range(3)]); e=lin(*[(1,p.t(i)) for i in range(3)]); v=lin(*[(1,p.t(j)) for j in (3,4,5)]); t6=p.t(6); one={'one':1}; c=p.ip(comb(*[(1,P(i)) for i in range(3)]),comb(*[(1,P(j)) for j in (3,4,5)]))
        S1=[]
        for j in (3,4,5):
            u=comb((2,P(j)),(2,T(j)),(-1,f(j)),(-AL,'psi'),*[(-BE,f(i)) for i in range(3)],((DE if E6[j-3] else -DE),f(6))); S1.append((M1,p.ip(u,u)))
        w=comb((1,'psi'),*[(-XX,f(i)) for i in range(3)],(-YY,f(6)),*[(-2*ZZ,P(j)) for j in (3,4,5)],*[(ZZ,f(j)) for j in (3,4,5)])
        lhs=lin((1,lin((Q(-122,7),one),(7,e),(Q(12,7),v),(-4,c))),(G,lin((1,e),(1,t6),(-3,one))),*S1,(1,p.ip(w,w)))
        c6=-(G+M1*(3*DE*DE+2*AL*DE*(3-2*K))+YY*YY-2*YY); assert c6>0
        assert not lin((1,lhs),(-1,lin((Q(-9,961),one),(Q(67,3255),e),(Q(-65,2604),v),(-c6,t6)))); n+=1; worst.append((K,c6))
    assert Q(67,3255)<Q(65,2604); print('formal identity exact in all',n,'patterns (rows 0,1,2 and 6 see any non-empty subsets of the three columns); c6 for K=1,2,3:',[str(x)+' = %.4f'%float(x) for x in sorted({c for k,c in worst})])
def closed():
    """no further row sees V: X=Y, 8|PX|^2<=2e, |PX|^2>=e^2/9 -> e<=9/4, but (K) reads -122/7+(61/7)e-4c>=0"""
    val=Q(-122,7)+Q(61,7)*Q(9,4)-Q(4,9)*Q(81,16); assert val==Q(-1,14) and Q(61,7)-Q(8,9)*Q(9,4)>0; print('closed case: (K) at e=9/4, c=e^2/9:',val)
def kappa():
    a=Q(5,3); k=min(((7-(1+a)*j)**2/(7*j),j) for j in range(1,8)); assert k==(Q(1,21),3); co=(9*a*a+(2*a-1-k[0])*9+(7-6*a)*9-36,-(7-6*a)+4,-(2*a-1-k[0])+4); assert co==(Q(-122,7),Q(7),Q(12,7)); print('(K): kappa =',k[0],'at three neighbours; coefficients',*map(str,co),'-4')
def genuine():
    import numpy as np; from hall_mid import Cfg,blow,h33
    rng=np.random.default_rng(11); err=0; n=0; low=1e9
    for tr in range(40):
        R=blow(h33(),int(rng.integers(1,4)),rng); perm=list(rng.permutation(3)); c=Cfg([R[0][k] for k in perm],R[1]); A,B,C=c.ctx; S=abs(c.F)>1e-12; I=np.eye(c.n,dtype=complex)
        for rep in range(8):
            E=list(rng.choice(C,int(rng.integers(1,5)),replace=False)); V=sorted({b for b in B for i in E if S[b,i]}); out=[r for r in C if r not in E and any(S[r,j] for j in V)]
            if not out: continue
            r=int(rng.choice(out)); M=len(V); K=sum(S[r,j] for j in V); X=I[E].sum(0); Y=I[V].sum(0); e,v=c.ip(X,X),c.ip(Y,Y); t=c.ip(I[r],I[r]); cc=c.ip(c.proj(A,X),c.proj(A,Y)); al,be,de,x,y,z=rng.uniform(-1,2,6); m1=y*z/de
            VV={j:2*(c.proj(A,I[j])+c.proj(C,I[j]))-I[j] for j in V}; s1=sum(c.ip(u,u) for u in (VV[j]-al*c.psi-be*X-(-1 if S[r,j] else 1)*de*I[r] for j in V)); w=c.psi-x*X-y*I[r]-z*(2*c.proj(A,Y)-Y); s2=c.ip(w,w)
            f1=v+9*M*al*al+M*be*be*e+M*de*de*t-6*al*v-2*be*(e+2*cc)+2*M*al*be*e+2*al*de*(M-2*K)*t; f2=9+x*x*e+y*y*t+z*z*v-2*x*e-2*y*t-2*z*v+2*x*z*(2*cc-e)
            err=max(err,abs(m1*s1+s2-m1*f1-f2)/(1+abs(m1*s1)+abs(s2))); n+=1; low=min(low,v-e)
    print('genuine realizations:',n,'choices of rows, columns, a further row and random weights; largest relative error of the general identity %.1e; smallest v-e %.3f'%(err,low)); assert err<1e-10 and low>-1e-9
if __name__=='__main__': kappa(); formal(); closed(); genuine()
