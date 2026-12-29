"""Standard-library sign checks for the lower endpoint. Run with python -S."""
from fractions import Fraction
from functools import reduce
from math import comb, isqrt

# Integer enclosures, scaled by a common denominator. Round outwards.
S = 10**48


class I:
    def __init__(self, a, b=None):
        self.lo, self.hi = (a*S, a*S) if b is None else (a, b)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if not isinstance(other, I):
            return NotImplemented
        return I(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        if not isinstance(other, I):
            return NotImplemented
        x = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(x)//S, -(-max(x)//S))

    def inv(self):
        assert self.lo > 0
        return I(S*S//self.hi, -(-S*S//self.lo))

    def sqrt(self):
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)


class P(dict):
    # Polynomials in e,w with interval coefficients
    def __init__(self, k=0):
        super().__init__(k if isinstance(k, dict) else {(0, 0): k if isinstance(k, I) else I(k)})

    def __add__(self, other):
        a = P(self)
        for k, v in P(other).items():
            a[k] = a.get(k, I(0))+v
        return a

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, other):
        a = P({})
        for (i, j), x in self.items():
            for (k, l), y in P(other).items():
                a[i+k, j+l] = a.get((i+k, j+l), I(0))+x*y
        return a

    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * I(k).inv()

    def inv(self):
        assert len(self) == 1
        return P(self[0, 0].inv())

    def sqrt(self):
        assert len(self) == 1
        return P(self[0, 0].sqrt())


def transform(f, axis, a, b, d):
    # Substitute (a+b*t)/(d*(1+t)), multiply by (d*(1+t))^n.
    n = max(k[axis] for k in f)
    g = {}
    for ij, x in f.items():
        i, j = ij[axis], ij[1-axis]
        for k in range(n+1):
            t = sum(comb(i,r)*a**(i-r)*b**r*comb(n-i,k-r)
                    for r in range(max(0,k-n+i),min(i,k)+1))
            idx = (k,j) if axis == 0 else (j,k)
            g[idx] = g.get(idx, I(0)) + x*I(t*d**(n-i))
    return g


def pos(f, *cuts, domain=(0,100)):
    if not cuts:
        assert len(f) == 1 and f[0,0].lo > 0
        return
    g = transform(f, 0, *domain, 1000)
    for a,b in zip(cuts,cuts[1:]):
        h = transform(g, 1, a, b, 1000)
        assert all(x.lo > 0 for x in h.values()), (a,b, [k for k,x in h.items() if x.lo<=0][:8])


def add(A,B): return tuple(x+y for x,y in zip(A,B))
def mul(s,A): return tuple(s*x for x in A)
def tr(A): return A[0],A[2],A[1],A[3]
def mm(A,B): return tuple(A[i]*B[j]+A[i+1]*B[j+2] for i in [0,2] for j in [0,1])
def prod(*args): return reduce(mm,args)
def mv(A,u): return (A[0]*u[0]+A[1]*u[1],A[2]*u[0]+A[3]*u[1])
def dot(x,y): return x[0]*y[0]+x[1]*y[1]
def quad(A,x): return dot(x,mv(A,x))
def det(A): return A[0]*A[3]-A[1]*A[2]
def adj(A): return A[3],-A[1],-A[2],A[0]
def pd(A,*cuts,**kw):
    pos(A[0],*cuts,**kw)
    pos(det(A),*cuts,**kw)

def outer(x,y): return tuple(a*b for a in x for b in y)
def rev(A): return A[0],-A[1],-A[2],A[3]


def costs():
    # The scalar inequalities in sections 2 and 3.
    d = Fraction
    assert 28**2 < 4*272 and d(26,306) < d(".088")
    assert d(1,3)+d(".1")*d(".585") < d(1,2)
    assert d(1,6)+d(".1")*d(".303") < d(1,5)
    assert 9*d(".585")==d("5.265")
    x = 1/d("12.265")
    assert 1-9*x < d(".267") and d(".733") > d(".85")**2
    assert (d("3.265")**2+2)*x*x < d(".085") < d(".33")-3*x
    assert 83*x > d("6.7") and 166*d(".1")<18
    assert 6/d("1.85")**2<d("1.8") and d("5.4")/d("1.85")**2<d("1.6")
    assert d("1.8")*d(".085")==d(".153")
    assert d(".18")+d(".54")+d("1.6")*d(".33")==d("1.248")
    assert 7*d(".54")+3*d("1.6")==d("8.58")
    assert d(".9")**2*36==d("29.16")
    assert d(".1")*d(".733")>d("1.2")**2*d(".1")*d(".267")
    assert (1-d(".088"))/3 == d(".304") == d(".2")+d(".104")


def check():
    one = P(1)
    E = (one,P(0),P(0),one)
    h = (1-P(3).sqrt())/4
    r,t = one/2-h,one/2-h/3
    H = (1-4*h*h,P(0),P(0),4*h*h)
    L = (H[0].inv(),P(0),P(0),H[3].inv())
    rho = (3*(1-r)*t*L[0]*L[3]/4).sqrt()
    # T = H^(-1/2) R H^(-1/2)
    T = ((3*r-1)*L[0]/2,rho,-rho,(1-3*t/2)*L[3])
    Y = mm(H,T)
    N = prod(tr(T),H,T)
    D = add(N,mul(-one/4,L))
    V = add(D,mul(one/4,E))
    W = add(prod(T,H,rev(N),H,tr(T)),mul(one/16,add(E,mul(-1,L))))
    B = add(T,mul(2,prod(tr(T),H,tr(T))))
    Z = add(prod(T,H,N),mul(-one/4,add(T,B)))
    pos(one/3-V[3])
    pos(V[1])
    pos(V[0]-one/3)
    pos(prod(T,H,T,H,T)[1])
    pd(add(mul(P(585)/1000,E),mul(-1,V)))
    pd(add(mul(P(303)/1000,E),mul(-1,W)))
    pd(add(mul(one/6,E),mul(-one/2,add(W,rev(W)))))
    pd(add(mul(P(36)/25,E),mul(-1,mm(tr(B),B))))
    for z in [P(-12)/100,P(114)/100]:
        pos((1+z*z)/3-quad(V,(one,z)))
    e,w = P({(1,0):I(1)}),P({(0,1):I(1)})
    u,U,p = (one,w),1+w*w,(1-e)/9
    v = quad(V,u)
    Q = 3*p*U+e*v
    span = (-120,400,800,1140)
    pos(35*U-144*dot(mv(D,u),mv(D,u)),*span)

    b,c = mv(B,u),mv(Y,u)
    C = add(mul(p*U,E),mul(e,outer(b,b)))
    s = (1-e)*U
    den = s+144*e*dot(mv(D,u),mv(D,u))
    delta = s-(1-9*e)*den
    Wb = rev(W)
    def cap(A,d):
        rate = P(2916)/100
        cost = (P(1248)-8580*e)/1000
        m = (A-cost*d)*Q-rate*e*d*quad(Wb,c)
        pos(m,*span)
        for dom in [(0,60),(60,100)]:
            pd(add(mul(m,C),mul(-rate*e*d*(v*Q-quad(C,c)),Wb)),*span,domain=dom)
    cap(2+7*e,one)
    cap((1+6*e)*den+2*s+40*e*delta,den)

    def form(L,d,mu,nu,domain):
        # L/d is the required sum of the three reverse excesses
        da = 40+60*w*w
        db = 1+4*(w-one/8)*(w-one/8)
        m = d*da*db
        a = 11*U*d*db
        l = (9-db)*d*da/2
        # Q, C and M represent Uq, UC and UP from the proof.
        M = add(mul(mu,C),mul(U,add(mul(nu,E),mul(-1,Wb))))
        Mc = mv(M,c)
        A = m*(mu*e*v+nu*U*(1-7*e))-U*da*db*(L-P(153)*d/1000)/36
        # A, a and alpha are Um times A, α and θ. l = mγ.
        alpha = A+a
        sigma = e*m*dot(c,Mc)-Q*A
        F = add(add(mul(sigma,E),mul(Q*m,M)),mul(-U*a,rev(D)))
        F = add(F,mul(e,add(mul(alpha,outer(b,b)),mul(-m,add(outer(Mc,b),outer(b,Mc))))))
        j = sigma-U*a/12+p*U*(alpha+l*(Q-U/4))
        z = add(add(mul(alpha,b),mul(-m,Mc)),mul(l/2,add(mul(Q-U/4,b),mul(-U,mv(Z,u)))))
        # F, j and z are B′, j′ and l′ in the Schur test.
        pd(F,*span,domain=domain)
        pos(j*det(F)-e*p*U*quad(adj(F),z),*span,domain=domain)
    form(2-2*e,one,3,P(0),(0,88))
    form((1-2*e)*den+s+60*e*delta,den,3,P(0),(0,88))
    form(2-2*e,one,2,P(104)/1000,(88,100))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    costs()
    check()
    print('Lower endpoint sign checks passed')
