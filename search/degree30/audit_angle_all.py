"""Exact scalar checks for the dimension-free angle bound.

The three bivariate polynomials have bidegrees at most (6,5).
For a polynomial in u and v on the unit square, the Bernstein
coefficient at (i,j) is the linear form taking u^a v^b to
binom(i,a) binom(j,b) / (binom(6,a) binom(5,b)).
"""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache


rho = Q(221,8640)


def M(x):
    return (11*x**6+6*x**5-4*x**4+42*x**3+137*x*x+384*x+1152)/72


def H(j,x,t):
    z,d = (t-x)/2,(t+x)/2
    w = Q(4,45)*(x-Q(3,2))
    R = (3848*z**3+6552*z*z+5344*z+3141+(2200*z+1080)*d*d)/8640-rho
    return M(x)-(x+3)*(24*w+((3+x*x/6)*w-j*R)*(x+t)**2)


@lru_cache(None)
def convert(n,i):
    """Weights for evaluating Bernstein coefficient i at nodes k/n."""
    weights = []
    for k in range(n+1):
        p = [Q(1)]
        for t in range(n+1):
            if k == t:
                continue
            # Multiply by (n*u-t)/(k-t), a Lagrange basis factor.
            p = [(n*a-t*b)/(k-t) for a,b in zip([Q(0)]+p,p+[Q(0)])]
        weights.append(sum(v*comb(i,a)/comb(n,a) for a,v in enumerate(p)))
    return weights


def minimum(j,l,r):
    grid = [[H(j,Q(3,2)+Q(u,4),l+(r-l)*Q(v,5)) for v in range(6)]
            for u in range(7)]
    return min((sum(a*b*grid[u][v] for u,a in enumerate(convert(6,i))
                    for v,b in enumerate(convert(5,k))),i,k)
               for i in range(7) for k in range(6))


def main():
    for x in map(Q,range(8)):
        alpha = Q(1,8)-Q(11,216)*x
        assert M(x)*(3-x)==3*(16+alpha*x*x*(x*x-1)**2)
        assert Q(7,144)==Q(1,8)-Q(11,216)*Q(3,2)
        assert 25*((18-138*x)*(Q(6,5)-x)**2+137*x*x*(2*x+3))==(
            3400*x**3+19005*x*x-6048*x+648)
    assert 6048**2 < 4*19005*648
    for j,l,r in ((0,-3,Q(6,5)),(1,-3,Q(-3,2)),(2,Q(-3,2),Q(6,5))):
        value,i,k = minimum(j,l,r)
        assert value > 0
        print(j,'minimum Bernstein coefficient',value,'at',i,k)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
