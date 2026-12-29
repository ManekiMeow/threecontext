"""Exact bounds on the graph of missing partners. No optimization or graph search."""

from fractions import Fraction as F
from math import isqrt
import sys


# Lower and upper bounds on l=1/sqrt(6).
lo, hi = F(40824829, 10**8), F(40824830, 10**8)
t = F(47, 100)
q, b = t / (1 - t*t), 1 / (1 + t)
a, g = 2*lo/9, F(1, 6) - 2*lo/9
# The constant part of (7) is decreasing in l.
base = 1 + q*t/4 + 10*g*b + a*b - F(5, 6) - 2*lo


def high(d):
    """Round sqrt(d)/2 - 1 upwards."""
    return F(1 + isqrt(d * 10**16), 2 * 10**8) - 1


def upper(degrees, triangles=0, w=4, walks=None):
    """Upper bound in (7). Only degrees strictly above four are listed."""
    h = len(degrees)
    if walks is None:
        walks = [(4-h)*d for d in degrees]
    minimum = [max((d*(d-6)+1)//2, int(d == 6)) for d in degrees]
    val = base
    for d, T, V in zip(degrees, minimum, walks, strict=True):
        u = high(d)
        # u/(2 sqrt(d)) = u/(4(1+u)), increasing.
        val += g*(1-b+q*t*h/4)*u*u + (2*hi/9)*q*u/(4*(1+u))
        val -= q*t*F((d-4)*(d-1), 144*d)
        val -= t**3*F(T, 36*d)
        val -= q*t**3*F((V-w)*(d-4)+(4-w)*V, 576*d)
    val -= t**3*F(max(triangles-sum(minimum), 0), 36*max(degrees))
    print(degrees, round(float(val), 8))
    assert val < -F(7, 100000)


def exceptional(h, removed, added):
    """The two displayed graphs, starting from the complete high-low cut."""
    from check_missing_projection import inverse

    J = [[F(int(i == j)) for j in range(10)] for i in range(10)]
    cross = [(i, j) for i in range(h) for j in range(h, 10) if (i, j) not in removed]
    for i, j in cross + added:
        J[i][j] = J[j][i] = F(11, 100)
    R = inverse(J)
    assert all(sum(row) > 0 for row in R)
    c = [row[i]-2*lo*sum(row) for i, row in enumerate(R)]
    val = (sum(c)-min(c))/9 + sum(map(sum, R))/6 - 2*lo - F(5, 6)
    print("exceptional", h, round(float(val), 8))
    assert val < -F(1, 1000)


def checks():
    assert 6*lo*lo < 1 < 6*hi*hi
    t0 = F(8, 17)
    assert (1-t0*t0)/t0**2*((2+2/(1+t0))*lo-F(1, 6)-5/(3*(1+t0))) > F(63, 250)
    assert base < 0
    assert (1+F(118, 1000))**2 < F(5, 4)
    for h in range(1, 5):
        u = high(10-h)
        assert h*u/(4*(1+u)) < F(1, 5)
    assert (1-b-q/5)*a*F(118, 1000) > q*t**3/36
    for d in [(6,), (8,), (5, 5), (5, 7), (6, 6), (6, 8), (7, 7)]:
        upper(d)
    upper((5, 5, 6), 3, 4, [5, 5, 8])
    upper((5, 6, 7), 7, 3, [5, 7, 10])
    upper((6, 6, 6), 7, 3, [7, 7, 7])
    upper((5, 5, 5, 5), 2, 2, [2]*4)
    exceptional(4, [(0, 8), (1, 9)], [(8, 9)])
    exceptional(3, [(0, 8), (0, 9), (1, 8), (1, 9), (2, 9)],
                [(8, 9), (8, 3), (8, 4), (9, 5), (9, 6), (9, 7)])


def controls():
    """Check (2)-(4) on exact positive controls with variable context sizes."""
    from itertools import permutations
    from audit_h33 import Data, h33, refined_h33
    from check_missing_projection import inverse

    def mv(M, x):
        return [sum(a*b for a, b in zip(row, x)) for row in M]

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def quad(M, x):
        return dot(x, mv(M, x))

    for make in (h33, refined_h33):
        sizes, G = make()
        data = Data(sizes, G)
        scale = sum(G[i][i] for i in data.C[0])
        p = [F(row[i], scale) for i, row in enumerate(G)]
        for A, B, C in permutations(data.C):
            I = range(len(A))
            M = [[F(3*int(i == j)) + F((i+2*j) % 7, 5) for j in I] for i in I]
            lhs = sum(p[A[j]]*sum(M[i][j]**2 for i in I) for j in I)
            cost = minimum = 0
            for Y in (B, C):
                # Use a general J in (2), and also a missing-supported J in (4).
                for sparse in (True, False):
                    lam = [F(3*i+2, 25) for i in I]
                    J = [[F(1) if i == j else
                          (F(0) if sparse and data.E[A[i]] & data.E[A[j]] & set(Y)
                           else F((i+j) % 5-2, 2*len(I))) for j in I] for i in I]
                    R = inverse(J)
                    part = sum(p[A[i]]*R[i][i] for i in I)
                    if sparse:
                        # Compare nonnegative rational multiples of 1 and 1/sqrt(6).
                        a0 = part + sum(map(sum, R))/6 - F(5, 6)
                        b0 = 2 + 2*sum(p[A[i]]*sum(R[i]) for i in I)
                        assert a0 >= 0 and b0 >= 0 and 6*a0*a0 >= b0*b0
                        continue
                    part += quad(R, lam) - 2*dot([p[i] for i in A], mv(R, lam))
                    lhs += part
                    side = 0
                    for v in Y:
                        S = [i for i in I if A[i] in data.E[v]]
                        W = inverse([[J[i][j] for j in S] for i in S])
                        T = [[M[i][j] for j in S] for i in S]
                        x = [F(G[v][A[i]], G[v][v]) for i in S]
                        y = [lam[i] for i in S]
                        assert sum(x) == 1
                        c = quad(W, [a+b for a, b in zip(x, y)])
                        side += p[v]*c
                        cost += p[v]*(dot(mv(T, x), mv(T, x)) + c)
                        L = range(len(S))
                        Q = [[W[i][j] + sum(row[i]*row[j] for row in T)
                              for j in L] for i in L]
                        V = inverse(Q)
                        z = mv(W, y)
                        low = quad(W, y) - quad(V, z) + (1+sum(mv(V, z)))**2/sum(map(sum, V))
                        minimum += p[v]*low
                    assert part >= side
            assert lhs >= cost >= minimum >= 0
        print(sizes, "all orderings passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    checks()
    if "--controls" in sys.argv:
        controls()
