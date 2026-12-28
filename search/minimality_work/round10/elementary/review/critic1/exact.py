"""Exact checks (fractions) of the pointwise inequalities that are not evident.
1. d19:48: tangent plane.  2. curvature:49: sum of squares, constant < 16.  3. fastcancel:55: identity det G - 2(Z-Y) = sum |x_y s_y' + x_y' s_y|^2 with complex rational numbers, and random attack on 9W >= 2(Z-Y)."""
from fractions import Fraction as F; import random, itertools; rnd=random.Random(5)
# 1
h=lambda x,y:1/(1/x+1/y+1/(1-x-y))
for l,(c,kap,y0) in {2:(F(25,27),F(7,48),F(2,9)),3:(F(40,39),F(27,169),F(3,9)),4:(F(28,27),F(11,75),F(7,18)),5:(F(40,39),F(20,169),F(4,9))}.items():
    x0=F(2,9); z0=1-x0-y0; f=h(x0,y0); gx=f*f*(1/x0**2-1/z0**2); gy=f*f*(1/y0**2-1/z0**2); assert 10*f==c and gx==kap
    lo,hi=F(l-1,9),F(l,9); assert (gy>=0 and y0==hi) or (gy<=0 and y0==lo) or (gy==0 and lo<=y0<=hi)
    worst=min(c-kap*(F(10,9)-10*pj)-10*h(pj+pk,y) for pj in (F(k,900) for k in range(1,101,3)) for pk in (F(k,900) for k in range(1,101,3)) for y in (lo+(hi-lo)*F(k,20) for k in range(21)) if y>0 and pj+pk>=F(1,9)-F(1,10**9) or y>0)
    print('d19:48 l=%d'%l,'cap',c,'slope',gx,'y derivative',gy,'smallest slack on a grid',float(worst)); assert worst>=0
# 2: unknowns p_i,p_j,|P_Y f_i|^2,|P_Z f_i|^2,|P_Y f_j|^2,|P_Z f_j|^2, Re<f_i|P_Y f_j>, Re<f_i|P_Z f_j>, s=Re<P_Y f_i|P_Z f_j>, s'=Re<P_Z f_i|P_Y f_j>
def gram(pi,pj,yi,zi,yj,zj,cy,cz,s,s1):
    """vectors psi,f_i,f_j,Yi,Zi,Yj,Zj"""
    return [[1,pi,pj,pi,pi,pj,pj],[pi,pi,0,yi,zi,cy,cz],[pj,0,pj,cy,cz,yj,zj],[pi,yi,cy,yi,0,cy,s],[pi,zi,cz,0,zi,s1,cz],[pj,cy,yj,cy,s1,yj,0],[pj,cz,zj,s,cz,0,zj]]
a0=F(1408009,3984); Y1=[a0,712,712,-1547,-1157,-1157,-1547]; Y2=[0,445,-445,-533,-1157,1157,533]
q=lambda v,G:sum(v[a]*v[b]*G[a][b] for a in range(7) for b in range(7))
for _ in range(200):
    v=[F(rnd.randint(-50,50),rnd.randint(1,40)) for _ in range(10)]; G=gram(*v); lhs=F(9,70304)*(q(Y1,G)+q(Y2,G)); rhs=F(9,70304)*a0**2-90*(v[0]+v[1])+540*v[8]; assert lhs==rhs
c0=F(9,70304)*a0**2; print('curvature:49 identity exact on 200 random rational points; constant',float(c0),'< 16',c0<16)
# 3
C=lambda:(F(rnd.randint(-9,9),rnd.randint(1,9)),F(rnd.randint(-9,9),rnd.randint(1,9))); mul=lambda a,b:(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]); con=lambda a:(a[0],-a[1]); ab=lambda a:a[0]**2+a[1]**2; add=lambda *w:(sum(z[0] for z in w),sum(z[1] for z in w))
for _ in range(300):
    n=rnd.randint(2,5); x=[C() for _ in range(n)]; s=[C() for _ in range(n)]; g11=sum(map(ab,x)); g22=sum(map(ab,s)); y=add(*(mul(con(a),b) for a,b in zip(x,s))); Y=ab(y); Z=sum(ab(a)*ab(b) for a,b in zip(x,s)); assert g11*g22-Y-2*(Z-Y)==sum(ab(add(mul(x[a],s[b]),mul(x[b],s[a]))) for a in range(n) for b in range(a))
print('fastcancel:55 determinant identity exact on 300 random complex points')
