"""exact algebra for the two spectral facts (part 2 of REPORT.md); rational arithmetic only.  Every line is one step of the written proof.
Sign conditions on intervals are decided by exact real root counting (Sturm), on two-parameter regions by the monotonicity argument of the text, whose two pieces are checked here."""
from sympy import symbols,Rational as R,expand,diff,simplify,Poly,factor,sqrt,nsimplify
a,b,e,q,s,t,x,y,u,r,T,m2,z=symbols('a b e q s t x y u r T m2 z',real=True); n_ok=0
def ok(c,text):
    global n_ok
    assert c is True or c==True,text
    n_ok+=1; print('ok ',text)
def zero(f): return expand(f)==0
def positive(f,v,lo,hi,strict=True):
    """f>0 on the closed interval [lo,hi] (strict), or f>=0 with zeros only at the end points (strict=False)"""
    P=Poly(expand(f),v); 
    if strict: return P.count_roots(lo,hi)==0 and P.eval((lo+hi)/2)>0
    while P.degree()>0 and P.eval(lo)==0: P=Poly(P.quo(Poly(v-lo,v)),v)
    while P.degree()>0 and P.eval(hi)==0: P=Poly(P.quo(Poly(hi-v,v)),v)
    return (P.degree()<=0 and P.eval(lo)>0) or (P.count_roots(lo,hi)==0 and P.eval((lo+hi)/2)>0)
p=lambda s:s**2*(s+3); h=lambda s:s**2*(s+1)
# 1. traces.  T = sum over the three unordered pairs of tr P_i P_j;  tr P_i = 9, Re tr P_1 P_2 P_3 = -1, dim W = n = 18+q, S = 2 Phi - 3, Phi = P_1+P_2+P_3
n=18+q; t1,t2,t3=27,27+2*T,27+3*(2*T)-6
ok(zero(sum((3*27,))-81),'tr Phi = 27'); trS=2*t1-3*n; trS2=4*t2-12*t1+9*n; trS3=8*t3-36*t2+54*t1-27*n
ok(zero(trS+3*q),'tr S = -3q'); ok(zero(trS3+3*trS2-6),'tr S^2 (S+3) = 6 in every dimension'); ok(zero(6+2*T-(R(39,2)+(trS2-9*q)/4)),'Q = 6 + 2T = 39/2 + (tr S^2 - 9q)/4, so Q <= 81/4 iff tr S^2 - 9q <= 3')
ok(zero(8*(-1)-(27-2*n)-(1+2*q)) ,'Lemma 1.4 with ranks 9,9,9 and trace -1: -8 >= 27 - 2 dim W, that is 2q+1 >= 0, so q >= 0 for an integer q')
# 2. Lemma 1.4, two-dimensional block with cosine t: eigenvalues 4t^2 -+ 4t - 1 of 8T-1
ok(zero(4*t**2-4*t-1+2-4*(t-R(1,2))**2) and zero((4*t**2-4*t-1)+(4*t**2+4*t-1)+2-8*t**2),'negative part of 8T-1 on a block is at least -2')
# 3. two unmarked values x+y=2
ok(zero(p(-x)+p(-(2-x))-4),'p(-x)+p(x-2) = 4'); ok(positive(diff(p(-x),x),x,R(1,100),R(199,100)) and zero(diff(p(-x),x)-3*x*(2-x)),"p(-x) = 3x^2-x^3 increases on [0,2]")
ok(zero(3*p(u/3)-(u**2+u**3/9)) and zero(6*p(u/6)-(u**2/2+u**3/36)),'three (six) equal positive parts with sum u contribute u^2+u^3/9 (u^2/2+u^3/36)')
# 4. claim (a): lowest unmarked value -a, a >= 3/2 is impossible for e>0 (and a > 3/2 for e=0)
f1=(3-a)*a**2+e*a**2+(a-e)**2+(a-e)**3/9; f2=(3-a)*a**2+e*(3-e)**2+(a-e)**2+(a-e)**3/9
ok(zero(diff(f1,a)-(R(8,3)*a*(3-a)+(4*a/3-2)*e+e**2/3)),'derivative in a on a >= 3-e: sum of nonnegative terms for 3/2 <= a <= 3')
g=diff(f2,a); ok(Poly(g,a).coeff_monomial(a**2)==R(-8,3),'derivative in a on a <= 3-e is concave in a'); ok(zero(g.subs(a,R(3,2))-(R(9,4)+2*(R(3,2)-e)+(R(3,2)-e)**2/3)),'it is 9/4+2u+u^2/3 at a=3/2, u=3/2-e >= 0'); ok(zero(g.subs(a,3-e)-e*(4-5*e/3)),'it is e(4-5e/3) >= 0 at a=3-e, 0<=e<=3/2')
ok(zero(f1.subs(e,a)-3*a**2) and 3*R(9,4)>6,'e >= a: value at least 3a^2 >= 27/4 > 6'); ok(zero(f2.subs(a,R(3,2))-6-e*(R(21,4)-R(9,2)*e+R(8,9)*e**2)),'value at a=3/2 is 6+e(21/4-9e/2+8e^2/9)'); ok(positive(R(21,4)-R(9,2)*e+R(8,9)*e**2,e,0,R(3,2)),'this is above 6 for 0<e<=3/2')
ok(zero(f1.subs(e,0)-(4*a**2-R(8,9)*a**3)) and (4*a**2-R(8,9)*a**3).subs(a,R(3,2))==6,'e=0: 4a^2-8a^3/9 <= 6 means a <= 3/2')
# 5. claim (b)
ok(zero(4+e*(3-e)**2+(2-e)**2/2-6-e*(2-e)*(R(7,2)-e)),'4+e(3-e)^2+(2-e)^2/2 = 6+e(2-e)(7/2-e)')
# 6. the bound for tr S^2
ok(zero(h(s)-(p(s)-2*s**2)) and zero(h(s)+18-(s+3)*(s**2-2*s+6)),'h = p-2s^2, h(s)+18 = (s+3)(s^2-2s+6)'); ok(zero((s**2-2*s+6)-9-(s+1)*(s-3)) ,'s^2-2s+6 >= 9 for s <= -1')
f=u**2/3+u**3/9; ok(zero(3*h(u/3)-f),'3h(u/3) = u^2/3+u^3/9'); ok(zero(R(7,4)-diff(f,u)-(R(3,2)-u)*(R(7,2)+u)/3),"f' <= 7/4 on [0,3/2]"); ok(zero(f.subs(u,a)-a**2*(a-1)-R(4,9)*a**2*(3-2*a)),'f(a)-a^2(a-1) = 4a^2(3-2a)/9 >= 0 for a <= 3/2')
# 7. the largest eigenvalue
ok(p(R(6,5))>6,'p(6/5) = %s > 6'%p(R(6,5))); ok(zero(p(x)-p(t)-diff(p(t),t)*(x-t)-(x-t)**2*(x+2*t+3)),'tangent: p(x)-p(t)-p\'(t)(x-t) = (x-t)^2 (x+2t+3)'); ok(-R(3,2)-2*R(2,5)+3>0,'x+2t+3 > 0 for x >= -3/2, t >= -2/5'); ok(zero(p(b)+3*p(-b/3)-(4*b**2+R(8,9)*b**3)),'p(b)+3p(-b/3) = 4b^2+8b^3/9'); v=(4*b**2+R(8,9)*b**3).subs(b,R(11,10)); ok(v>6,'at b=11/10: %s > 6'%v); ok((3+R(11,10))/2==R(41,20),'F = (3+S)/2 < 41/20')
# 8. sharpness of the relaxed bounds: spectrum -3/2, 1/2, 1/2, 1/2, 0,...
ok(p(-R(3,2))+3*p(R(1,2))==6 and R(9,4)+3*R(1,4)==3 and -R(3,2)+3*R(1,2)==0,'the spectrum -3/2,1/2,1/2,1/2,0,.. satisfies all trace conditions with tr S^2 = 3')
# 9. exact root of 4b^2+8b^3/9 = 6
from sympy import real_roots; w=[z_ for z_ in real_roots(Poly(8*b**3+36*b**2-54,b)) if z_>0][0]; print('largest eigenvalue allowed by the argument:',((3+w)/2).evalf(8),'= (3+b)/2 with b =',w.evalf(8)); print(n_ok,'steps verified')
