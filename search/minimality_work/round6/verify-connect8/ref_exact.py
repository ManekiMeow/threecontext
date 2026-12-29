"""Referee: exact (rational / symbolic) certificates for C8-FIFTY, C8-RPM, C8-RAYS, C8-WIDE, C8-THREE, C8-PMSUM.
Everything here is exact arithmetic (sympy Rational, Sturm sequences); no floats decide anything."""
import sympy as sp
R=sp.Rational
p=sp.symbols('p',real=True)
def pos_on(poly,lo,hi,name):
    P=sp.Poly(sp.expand(poly),p); n=P.count_roots(lo,hi); mid=P.eval((lo+hi)/2); ok=(n==0 and mid>0)
    print("  %-62s roots in [%s,%s]: %d, value at midpoint > 0: %s  => %s"%(name,lo,hi,n,bool(mid>0),"POSITIVE" if ok else "FAIL")); return ok
w=R(1,50)
print("(1) n>=4 inequality, sqrt2 replaced by the larger rational 141422/100000 (square > 2: %s)"%(R(141422,100000)**2>2))
q2=R(141422,100000); a=R(1,4)-w
pos_on((R(9,11)*a-R(3,4)*(p+a))-(9*q2/4)*(w-p)*(p+a),0,w,"(9/11)a/(p+a)-3/4 > (9 sqrt2/4)(1/50-p)")
print("(2) n=3 (ii): |r| <= kF with k=(3+sqrt27)/(2(1-F^2/2)), F^2<=11/50; sqrt27 < 5.19616: %s"%(R(519616,100000)**2>27))
F2=R(11,50); k=(3+R(519616,100000))/(2*(1-F2/2)); print("   k <= %s = %.5f, 2k^2 <= %.5f (claimed 4.605, 42.41): %s %s"%(k,float(k),float(2*k**2),k<=R(4605,1000),2*k**2<=R(4241,100)))
A=R(24,100)+p/2
pos_on(R(9,11)*(A-p)-R(3,4)*A-(w-p)*R(4241,100)*11*p/4*A,0,w,"(9/11)(1-p/(.24+p/2))-3/4 > (1/50-p)*42.41*11p/4")
print("(3) n=3 (i): d/F >= 3c/A' >= (3/11)/(27/100) = %s = %.5f >= 1.0101: %s"%(R(3,11)/R(27,100),float(R(3,11)/R(27,100)),R(3,11)/R(27,100)>=R(10101,10000)))
dd=R(3,11)/R(27,100); print("   -chi(r_2)/F^2 >= %.5f > 1/4+... need > 1/4: %s (claimed .439: %s); sin of half angle %.5f, squared < 1/2: %s"%(float((dd**2+3*dd)/(9+dd**2*F2)),(dd**2+3*dd)/(9+dd**2*F2)>R(1,4),(dd**2+3*dd)/(9+dd**2*F2)>=R(439,1000),float(R(3,2)/(dd+R(3,2))),(R(3,2)/(dd+R(3,2)))**2<R(1,2)))
# range of A'
nu,om,c,F,x1,x2,y1,y2=sp.symbols('nu omega c F x1 x2 y1 y2',real=True)
print("(4) algebra of C8-RPM and its shifted form")
r1=x1+sp.I*y1; r2=x2+sp.I*y2
re=lambda z: sp.re(sp.expand(z))
lhs=c*re((3+sp.conjugate(r1)*F)*(3+r2*F)); dist=(x1-x2)**2+(y1-y2)**2; dot=x1*x2+y1*y2; pp=c*F**2
rpm1=R(3,4)+(nu-R(1,4))*dot+(om-pp)*dist/4-lhs
rpm2=R(3,4)+(nu-R(1,4))*dot+om*dist/4-c*((3+F*(x1+x2)/2)**2+(F*(y1+y2)/2)**2)
print("   two forms of C8-RPM equal:",sp.simplify(sp.expand(rpm1-rpm2))==0)
Ap=R(1,4)-nu+(pp+om)/2; d=3*c*F/Ap; vv=(x1+d)*(x2+d)+y1*y2
sh=-(9*c*(1-pp/Ap)-R(3,4))+(om-pp)*(x1**2+y1**2+x2**2+y2**2)/4-Ap*vv
print("   shifted form equal:",sp.simplify(sp.together(sp.expand(rpm1)-sh))==0)
a0,t=sp.symbols('a0 t',positive=True); cc,FF=sp.symbols('cc FF',positive=True)
ts=3*cc*FF/(cc*FF**2+a0); print("   min_t c(3-tF)^2+a t^2 = 9ca/(cF^2+a):",sp.simplify(cc*(3-ts*FF)**2+a0*ts**2-9*cc*a0/(cc*FF**2+a0))==0)
print("(5) V-lemma algebra")
z,zi,zj,mu=sp.symbols('z z_I z_J mu',real=True)
print("   v identity:",sp.expand(zi**2+(mu+zi)*(z-zi)+zj**2-2*mu**2-(z*(zi+zj)-(zj-mu)*(z-zj-mu)-mu*(zi+mu)))==0)
q,de=sp.symbols('q delta',positive=True); 
uI=(1-q)*de; uJ=q*de; z2=(1-de)/de
print("   (z z_I)^2 = (1-q)/(1+q de/(1-de)):",sp.simplify(z2*uI/(1-uI)-(1-q)/(1+q*de/(1-de)))==0,"  (z z_J)^2 = q/(1+(1-q)de/(1-de)):",sp.simplify(z2*uJ/(1-uJ)-q/(1+(1-q)*de/(1-de)))==0)
W=q*(1-q); print("   sum of squares = (6-4w)/(6+w):",sp.simplify(2*(1-q)/(2+q)+2*q/(3-q)-(6-4*W)/(6+W))==0,"  product (2+q)(3-q)=6+w:",sp.expand((2+q)*(3-q)-6-W)==0)
W_=sp.symbols('w',positive=True)
print("   AM-GM: (10w+(2/5)(6+w))^2-16w(6+w) = (10w-(2/5)(6+w))^2:",sp.expand((10*W_+R(2,5)*(6+W_))**2-16*W_*(6+W_)-(10*W_-R(2,5)*(6+W_))**2)==0,"  value at w=1/4: %s; (sqrt2-1/8)^2 > 8/5: %s"%((6+6*R(1,4))/(6+R(1,4))+R(2,5),bool((sp.sqrt(2)-R(1,8))**2>R(8,5))))
print("(6) C8-THREE polynomial identity and bound")
f,s=sp.symbols('f s',positive=True); aa=f*s; T=f**2+3; D=3*f+T*aa; Fq=f**2
G=9+9*s-(Fq**2+3*Fq+3)*s**2+(Fq**2+5*Fq+3)*s**3
print("   difference = 3 f^3 G:",sp.expand(2*f**2*(D+aa)*(9+aa**2)-(3*f-aa)*(D**2+f**2*aa**2)-3*f**3*G)==0,"  9-21*4/27 =",9-21*R(4,27))
print("(7) C8-WIDE / C8-RAYS algebra")
K,S=sp.symbols('K S',positive=True); S0=2*K/(9+K)
print("   root S=2K/(9+K):",sp.simplify(S0**2*(81-K**2)+4*K**2*S0-4*K**2)==0,"  K=9/7 <-> nu =",(3/R(9,7)+1)/4,"  K=9 <-> nu =",(R(3,9)+1)/4,"  K=-7 <-> nu =",(R(3,-7)+1)/4)
tt,tp,pn,qn=sp.symbols('t tp pn qn',positive=True)
print("   Gram criterion: (1-p|f|^2)(1-q|f'|^2)-pq|<f|f'>|^2 times (9+t)(9+t') = (*):",sp.simplify((1-pn*(1+tt)/(9+tt))*(1-qn*(1+tp)/(9+tp))*(9+tt)*(9+tp)-(9+tt-pn*(1+tt))*(9+tp-qn*(1+tp)))==0)
