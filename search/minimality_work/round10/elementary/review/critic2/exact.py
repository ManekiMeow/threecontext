"""Exact checks (fractions, integers) of numbers that the four reports take over: strict expansion for 2, 3, 4, 5 events, caps, leaf tangents, the constant 1/15 of elem.py 81.  Written from the statements, not from the scripts of the part facts."""
from fractions import Fraction as Q
from itertools import product
def minors(M):
    M=[[Q(x) for x in r] for r in M]; out=[]; d=Q(1)
    for k in range(len(M)):
        d*=M[k][k]; out.append(int(d)); assert M[k][k]>0
        for i in range(k+1,len(M)):
            f=M[i][k]/M[k][k]; M[i]=[a-f*b for a,b in zip(M[i],M[k])]
    return out
L=[[465],[243,3398],[-574,2694,3722],[1148,-207,-1750,3668],[1186,304,-2444,1961,4818],[-2150,496,3143,-7249,-3086,14498],[-2528,-510,5040,-4669,-9522,7755,19044],[-956,-2111,-1397,-3656,541,7752,0,7312],[-1191,-4106,-703,-532,-5298,0,10025,-9,10596]]
n=['s','x','y','b','e','Pb','Pe','Tb','Te']; M=[[L[max(i,j)][min(i,j)] for j in range(9)] for i in range(9)]; print('two events: minors',minors(M))
# inner products [v,w] = 9 Re<v|w> of f_x,f_y in C and f_b,f_e in B with the edges x-e, y-b, y-e: every product as a linear form in the free numbers
tab={}
def put(a,b,**k): tab[a,b]=tab[b,a]=k
for v in n[1:]: t={'x':'tx','y':'ty','b':'tb','e':'te'}[v[-1]]; put('s',v,**{t:1})
put('s','s',one=9)
for v in 'xybe': put(v,v,**{'t'+v:1})
put('x','y'); put('b','e'); put('x','b'); put('x','e',tx=1); put('y','b',q=1); put('y','e',ty=1,q=-1)
put('x','Pb',c=1); put('x','Pe'); put('y','Pb'); put('y','Pe'); put('x','Tb'); put('x','Te',tx=1); put('y','Tb',q=1); put('y','Te',ty=1,q=-1)
for O in 'PT':
    for a,b in (('b','b'),('b','e'),('e','b'),('e','e')): put(a,O+b,**{O+''.join(sorted(a+b)):1}); put(O+a,O+b,**{O+''.join(sorted(a+b)):1})
put('Pb','Tb'); put('Pe','Te'); put('Pb','Te',u1=1); put('Pe','Tb',u2=1)
S={}
for i,j in product(range(9),repeat=2):
    for k,v in tab[n[i],n[j]].items(): S[k]=S.get(k,0)+M[i][j]*v
S={k:v for k,v in S.items() if v}; print('identity',S); assert S==dict(one=4185,tx=-3720,ty=-3720,tb=-248,te=-248,c=992)
# (10.7)/(10.8): 0 <= 120 d + 8 u - 32 c - 135 against 0 < 31(135 - 120 d - 8 u + 32 c)
# three events
kap=lambda m,a:min((m-(1+a)*k)**2/(m*Q(k)) for k in range(1,m+1)); a=Q(5,3); k=kap(7,a); assert k==Q(1,21)
# (10.1) for the complement: (9-u,9-d,9-d-u+c) in place of (d,u,c)
c0=9*a*a+(2*a-1-k)*9+(7-6*a)*9-36; cd=-(7-6*a)+4; cu=-(2*a-1-k)+4; print('(10.4)',c0,cd,cu); assert (c0,cd,cu)==(Q(-122,7),7,Q(12,7))
for K in (1,2,3):
    e=3-2*K; w=Q(80,9); al,be,ga=Q(6,31),Q(3,10),Q(1,16)
    s1=dict(one=3*al*al*9,d=3*(2*al*be+be*be)-2*be,u=1-2*al*3,c=-4*be,h=-2*ga,t=3*ga*ga+2*e*ga*al)
    x,y,z=Q(2),Q(10,33),Q(11,6); s2=dict(one=Q(9),d=x*x-2*x-2*x*z,u=z*z-2*z,c=4*x*z,h=2*y*z,t=y*y-2*y)
    f={i:w*s1[i]+s2[i] for i in s1}; f['one']+=c0-3*Q(4,21); f['d']+=cd+Q(4,21); f['u']+=cu; f['c']-=4; f['t']+=Q(4,21); print('three events K',K,{i:str(v) for i,v in f.items()},float(f['t'])); assert f['c']==f['h']==0 and f['one']<0 and f['t']<0 and f['d']>0>f['d']+f['u']
assert c0+(cd+cu)*Q(9,4)-Q(4,9)*Q(81,16)==Q(-1,14) and cd+cu-Q(8,9)*Q(9,4)>0
# four and five events
assert kap(5,Q(1))==Q(1,15) and kap(4,Q(3,4))==Q(1,32) and kap(6,Q(4,3))==Q(1,18)
def ineq(m,a,b):  # (10.3) with (d+u)^2/9 >= (2b(d+u)-b^2)/9 : constant, coefficient of d, coefficient of u
    k=kap(m,a); return 9*a*a+b*b/9,2*a-2-k-2*b/9,m+1-6*a-2*b/9
f=ineq(4,Q(3,4),Q(27,4)); g=ineq(6,Q(4,3),Q(45,4)); print('four events',f,g)
# complement: d -> 9-u, u -> 9-d
tot=(2*f[0]+g[0]+9*g[1]+9*g[2],2*f[1]-g[2],2*f[2]-g[1]); print(tot,'at d=u=3:',tot[0]+3*tot[1]+3*tot[2]); assert tot[1]<0 and tot[2]<0 and tot[0]+3*tot[1]+3*tot[2]==Q(-5,24)
# caps: maximum of 1/(1/x+1/y+1/z) over x+y+z=1, (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9 (concave, homogeneous of degree 1): exact by the supporting plane at the claimed point
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import elem
lo=lambda a:Q(a-1,9); hi=lambda a:Q(a,9)
def best(a,b):
    """the maximizer: x=y=z=1/3 clipped; for given clipped sets the rest shares equally (concave symmetric function, all partial derivatives (h/x)^2)"""
    B=[(lo(a),hi(a)),(lo(b),hi(b)),(Q(0),Q(1))]; val=None
    for st in product((0,1,2),repeat=3):       # 0 lower end, 1 upper end, 2 free
        fix=[None if s==2 else B[i][s] for i,s in enumerate(st)]; free=[i for i in range(3) if fix[i] is None]; rest=1-sum(x for x in fix if x is not None)
        if not free:
            if rest: continue
            pt=fix
        else: pt=[rest/len(free) if x is None else x for x in fix]
        if any(not l<=x<=h for x,(l,h) in zip(pt,B)) or min(pt)<=0: continue
        v=1/sum(1/x for x in pt)
        if val is None or v>val[0]: val=(v,pt)
    v,pt=val; g=[(v/x)**2 for x in pt]           # supporting plane: h(q) <= sum g_i q_i ; maximize over the box and x+y+z=1 (a linear program with one equation: greedy)
    top=max(sum(gi*q for gi,q in zip(g,p)) for p in corners(B)); assert top==v,(a,b,top,v); return v
def corners(B):
    for i in range(3):
        o=[j for j in range(3) if j!=i]
        for s in product((0,1),repeat=2):
            p=[None]*3
            for j,t in zip(o,s): p[j]=B[j][t]
            p[i]=1-p[o[0]]-p[o[1]]
            if B[i][0]<=p[i]<=B[i][1]: yield p
for a in range(1,10):
    for b in range(a,11-a):
        if (a,b)==(1,1): continue
        c=Q(*elem.cap((a,b))); v=10*best(a,b); assert v<=c or (a==1 and c==Q(2,5)),(a,b,v,c)
        if a==1 and b==9: assert v==c==Q(80,297)
        if v!=c: print('class',(a,b),'own maximum',v,'code',c,'(weaker)' if v<c else '(leaf bound 2/5)')
m=min(1-Q(9,10)*Q(*elem.cap(d)) for d in [(2,b) for b in range(2,9)]); print('smallest deficit of an event with two neighbours in one context',m); assert m==Q(1,15) and 1-Q(9,10)*Q(2,5)==Q(16,25)
# leaf: p_x <= phi(p_y), phi(q)=q(1-9q)/(1-5q); tangents of elem.py 84 in t=10p: 10-4tx-9ty>=0, 128-125tx-99ty>=0
phi=lambda q:q*(1-9*q)/(1-5*q); dphi=lambda q:((1-18*q)*(1-5*q)+5*q*(1-9*q))/(1-5*q)**2
for q,(k,l,m_) in ((Q(1,9),(10,4,9)),(Q(4,45),(128,125,99))): assert k-10*l*phi(q)-10*m_*q==0 and l*dphi(q)+m_==0
print('tangents ok, phi at 1/15 =',phi(Q(1,15)),dphi(Q(1,15)))
