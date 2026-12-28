"""Own exact check of facts/REPORT.md section 10 (strict expansion), on which the list of pair types rests: 2 <= s <= 8 events have at least s+1 neighbours.
Linear forms are dictionaries {monomial: Fraction}; Gram products are written from the rules R1-R6 of that section, everything else is recomputed here."""
from fractions import Fraction as Q
def add(*T):
    o={}
    for c,f in T:
        for k,v in f.items(): o[k]=o.get(k,0)+Q(c)*v
    return {k:v for k,v in o.items() if v}
def kappa(m,a): return min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def base(m,a,d,u,c):                      # (10.1): 0 <= 9a^2 + (2a-1-kappa) d + (m-6a) u - 4c
    return add((9*a*a,{1:Q(1)}),(2*a-1-kappa(m,a),d),(m-6*a,u),(-4,c))
def lower(d,u):                           # (10.2) without the square: 4c >= (d+u)^2/9 - (u-d);  -(d+u)^2/9 <= (b^2-2b(d+u))/9
    return lambda b:add((Q(b)**2/9,{1:Q(1)}),(-2*Q(b)/9,d),(-2*Q(b)/9,u),(1,u),(-1,d))
one={1:Q(1)}; d={'d':Q(1)}; u={'u':Q(1)}; c={'c':Q(1)}; d1=add((9,one),(-1,u)); u1=add((9,one),(-1,d)); c1=add((9,one),(-1,d),(-1,u),(1,c))
# s=5
a=Q(1); f=add((1,base(5,a,d,u,c)),(4,c)); print('s=5: 0 <=',add((1,f),(1,u),(-1,d)),'- (d+u)^2/9, kappa',kappa(5,a))
# s=4
f=add((1,base(4,Q(3,4),d,u,c)),(4,c),(1,lower(d,u)(Q(27,4)))); g=add((1,base(6,Q(4,3),d1,u1,c1)),(4,c1),(1,lower(d1,u1)(Q(45,4)))); t=add((2,f),(1,g)); print('s=4:',f,g,'2f+g =',t,' at d=u=3:',t[1]+3*t['d']+3*t['u']); assert t['d']<0 and t['u']<0 and t[1]+3*t['d']+3*t['u']<0
# s=3
e=base(7,Q(5,3),d1,u1,c1); print('s=3: (10.4)',e,'kappa',kappa(7,Q(5,3)))
for K in (1,2,3):
    # S1 = sum_i |V_i - x psi - y X - e_i z f_r|^2 ; S2 = |psi - 2X - (10/33) f_r - (11/6) Q|^2
    x,y,z=Q(6,31),Q(3,10),Q(1,16); s=3-2*K; tr={'t':Q(1)}; h={'h':Q(1)}
    S1=add((1,u),(-2*x*3,u),(-2*y,add((2,c),(1,d))),(-2*z,h),(3*x*x*9,one),(3*2*x*y,d),(3*y*y,d),(2*s*z*x,tr),(3*z*z,tr))
    p,q=Q(10,33),Q(11,6); S2=add((9,one),(4,d),(p*p,tr),(q*q,u),(-4,d),(-2*p,tr),(-2*q,u),(4*q,add((2,c),(-1,d))),(2*p*q,h))
    tot=add((1,e),(Q(4,21),add((1,d),(1,tr),(-3,one))),(Q(80,9),S1),(1,S2)); print('  K',K,tot); assert set(tot)<={1,'d','u','t'} and tot[1]<0 and tot['t']<0 and tot['u']<0<tot['d']<-tot['u']
v=lambda x:Q(-122,7)+Q(61,7)*x-Q(4,9)*x*x; assert add((1,e),(4,c))=={1:Q(-122,7),'d':Q(7),'u':Q(12,7)}; print('  case 2 at 9/4:',v(Q(9,4)),'slope',Q(61,7)-Q(8,9)*Q(9,4))
# s=2
N=['psi','x','y','b','e','Pb','Pe','Tb','Te']; L=[[465],[243,3398],[-574,2694,3722],[1148,-207,-1750,3668],[1186,304,-2444,1961,4818],[-2150,496,3143,-7249,-3086,14498],[-2528,-510,5040,-4669,-9522,7755,19044],[-956,-2111,-1397,-3656,541,7752,0,7312],[-1191,-4106,-703,-532,-5298,0,10025,-9,10596]]
T=lambda k:{'t'+k:Q(1)}; q={'q':Q(1)}; G={('psi','psi'):add((9,one))}
for k in 'xybe': G['psi',k]=G[k,k]=T(k)
for k in 'be':
    for W in 'PT': G['psi',W+k]=T(k); G[k,W+k]=G[W+k,W+k]={W+k:Q(1)}
G['x','e']=G['x','Te']=T('x'); G['y','b']=G['y','Tb']=q; G['y','e']=G['y','Te']=add((1,T('y')),(-1,q)); G['x','Pb']=c
G['b','Pe']=G['e','Pb']=G['Pb','Pe']={'PP':Q(1)}; G['b','Te']=G['e','Tb']=G['Tb','Te']={'TT':Q(1)}; G['Pb','Te']={'PbTe':Q(1)}; G['Pe','Tb']={'PeTb':Q(1)}      # all other products are 0
tot=add(*[((1 if i==j else 2)*L[i][j],G.get((N[j],N[i]),G.get((N[i],N[j]),{}))) for i in range(9) for j in range(i+1)]); print('s=2: sum M[v,w] =',tot)
M=[[Q(L[max(i,j)][min(i,j)]) for j in range(9)] for i in range(9)]; det=Q(1); piv=[]
for k in range(9):
    piv.append(M[k][k]); det*=M[k][k]; assert M[k][k]>0
    for i in range(k+1,9):
        r=M[i][k]/M[k][k]; M[i]=[a-r*b for a,b in zip(M[i],M[k])]
print('  pivots positive, determinant',det)
# (10.7): 8 sum |V_i - H/8|^2 over the eight other events, W = 3psi-2(P+T)X+X, H=(11psi-2Y)/4
WP=add((27,one),(-3,d)); WY=add((3,u),(-1,d),(-2,c)); W7=add((8,add((9,one),(-1,d))),(-2,add((Q(11,4),WP),(Q(-1,2),WY))),(Q(121*9,16),one),(Q(-44,16),u),(Q(4,16),u)); print('  (10.7) times 16:',add((16,W7)))
target=add((-31,add((16,W7)))); sub={}
for k,vv in tot.items():
    kk={'tx':'d','ty':'d','tb':'u','te':'u'}.get(k,k); sub.setdefault(kk,set()).add(vv)
assert {k:next(iter(s)) for k,s in sub.items()}==target and all(len(s)==1 for s in sub.values()); print('  sum M[v,w] = -31 * 16 * (10.7): contradiction exact')
