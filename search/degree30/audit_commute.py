"""Exact algebra check for the fourth-moment bound. Python stdlib only.

Reduce noncommuting words using A_i^2=1. In a trace, additionally
identify cyclic rotations and impose tr A_i=0. No finite-dimensional
matrix identities, approximations or spectral assumptions are used
in the word checks. The final scalar checks use the stated intervals.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def reduce_word(w):
    result = []
    for c in w:
        if result and result[-1] == c:
            result.pop()
        else:
            result.append(c)
    return ''.join(result)


@lru_cache(None)
def cyclic(w):
    while len(w) > 1 and w[0] == w[-1]:
        w = w[1:-1]
    return min((w[i:]+w[:i] for i in range(len(w))), default='')


class Poly(dict):
    @staticmethod
    def cast(v):
        return v if isinstance(v, Poly) else Poly({'':Q(v)})

    def __add__(self, other):
        p = self.copy()
        for w,c in Poly.cast(other).items():
            p[w] = p.get(w,0)+c
            if not p[w]:
                del p[w]
        return Poly(p)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-1)*other

    def __rsub__(self, other):
        return other + (-1)*self

    def __mul__(self, other):
        p = defaultdict(Q)
        for u,c in self.items():
            for v,d in Poly.cast(other).items():
                p[reduce_word(u+v)] += c*d
        return Poly({w:c for w,c in p.items() if c})

    def __rmul__(self, other):
        return Poly.cast(other)*self

    def __pow__(self, n):
        p = Poly.cast(1)
        for _ in range(n):
            p *= self
        return p

    def star(self):
        return Poly({w[::-1]:c for w,c in self.items()})


def zero_trace(x):
    p = defaultdict(Q)
    for w,c in x.items():
        w = cyclic(w)
        if len(w) != 1:
            p[w] += c
    assert not any(p.values()), {w:c for w,c in p.items() if c}


def comm(x,y):
    return x*y-y*x


def anti(x,y):
    return x*y+y*x


def norm(x,w=1):
    return w*x*x.star()


a,b = Q(1,8),Q(11,216)
c,eta = Q(4,45),Q(7,144)
beta,rho = Q(55,54),Q(221,8640)
A = [Poly({w:1}) for w in 'abc']
P = [Q(1,2)*(x+1) for x in A]
S = sum(A)
C = [comm(S,x) for x in A]
B = [x*y for x,y in zip(A,C)]
L,T = sum(B),sum(y*y for y in B)
K = [comm(A[i-2],A[i-1]) for i in range(3)]
W = Q(2,15)+c*S
V = 2*W+eta
U = a+b*S
D = sum((x*y*x-Q(1,4)*x)**2 for x in P for y in P if x!=y)


def z(x):
    return Q(1,2)*anti(S,x)


def d(x):
    return Q(1,2)*comm(S,x)


def H(x):
    return a*(5*z(z(x))+d(d(x)))+b*(7*z(z(z(x)))+5*z(d(d(x))))


def mu(func):
    return sum(func(x)*x.star() for x in C)


def main():
    zero_trace(16*D-12*S**2+S**4+T)
    zero_trace(S*T-4*S**3+Q(2,5)*S**5)
    J = sum(norm(k,U*S**2) for k in K)
    F = U*S**2*(1-S**2)*(9-S**2)
    zero_trace(J-F-mu(H))
    p = Q(1,4)*sum(norm(comm(S,k),W) for k in K)
    q = Q(1,4)*sum(norm(anti(S,k),V) for k in K)
    zero_trace(p-3*W*T+sum(norm(z(x),W) for x in C)+W*L**2+Q(1,2)*c*L*T)
    variance = Poly()
    for i,k in enumerate(K):
        g = C[i-1]-C[i-2]
        assert 2*anti(S,k)==anti(g,A[i])
        variance += Q(1,16)*norm(comm(g,A[i]),V)
    zero_trace(q+variance-Q(3,4)*V*T-Q(1,2)*c*L*T)
    zero_trace(11*S**2+Q(11,3)*S**3-16*D-U*S**2*(1-S**2)**2
               -T-beta*S*T+F)
    print('Exact noncommutative trace identities passed')

    # Each expression below has degree <= 3 separately in z and d.
    # Agreement on a 4 by 4 interpolation grid proves the identities.
    for x in map(Q,range(4)):
        for y in map(Q,range(4)):
            w = Q(2,15)+c*x
            r = (w-a-3*b*x)*y*y + (2*w+eta-a-b*x)*x*x
            assert 2160*r == (18-138*x)*y*y+137*x*x*(2*x+3)
            h = a*(5*x*x+y*y)+b*(7*x**3+5*x*y*y)
            s = 1+beta*x+h-(Q(9,2)-x*x)*w-Q(3,4)*eta
            assert 8640*s == 3848*x**3+6552*x*x+5344*x+3141+(2200*x+1080)*y*y
        assert 50*((18-138*x)*(Q(11,10)-x)**2+137*x*x*(2*x+3)) == (
            6800*x**3+36630*x*x-10329*x+1089)
        assert 3848*x**3+6552*x*x+5344*x+3141+(2200*x+1080)*(x+Q(3,2))**2 == (
            6048*x**3+14232*x*x+13534*x+5571)
    assert 10329**2 < 4*36630*1089
    for A3,A2,A1,A0 in ((3848,6552,5344,3141),(6048,14232,13534,5571)):
        assert (2*A2)**2 < 12*A3*A1
        assert -A3+A2-A1+A0 >= 8640*rho
    print('Exact scalar checks passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
