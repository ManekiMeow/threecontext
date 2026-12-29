"""Small rational calculations for MARKED_SEVEN.md. Standard library only."""

from fractions import Fraction as Q
from math import isqrt


def positive(fn):
    """Check a quadratic on 9/35 <= t <= 9/25 by interpolation."""
    t0, t1 = Q(9, 35), Q(9, 25)
    c = fn(t0)
    assert c > 0 and fn(t1) > 0
    a = 2 * (c + fn(t1) - 2*fn((t0+t1)/2))
    b = fn(t1) - a - c
    if a > 0 and 0 < -b < 2*a:
        assert 4*a*c > b*b


def det(G):
    """Bareiss elimination with nonzero leading minors."""
    B = [list(row) for row in G]
    last = 1
    for i in range(len(G)-1):
        for j in range(i+1, len(G)):
            for k in range(i+1, len(G)):
                u, r = divmod(B[i][i]*B[j][k] - B[i][k]*B[j][i], last)
                assert not r
                B[j][k] = u
        last = B[i][i]
    return B[-1][-1]


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    x = Q(9,35)
    assert all(1-t >= (Q(127,125) - Q(3,5)*t)**2 for t in (x, Q(9,25)))
    U = 6*Q(11,60)**2 + 3*Q(8,15)**2 + (Q(11,60)+Q(3,100))**2 - Q(11,60)**2
    assert U == Q(10669,10000)

    a, b, w = Q(958,1000), Q(1448,1000), Q(806,1000)
    assert 0 < w < a - a**3/(a+b)**2 < a < 1 < b
    assert (9-Q(9,25)-b*b)/8 > w*w
    target = Q(4423,500)
    def goal(t):
        return target + (Q(1,4) - U/(2*w))*t

    positive(lambda t: goal(t)-b)
    positive(lambda t: (goal(t)-b)**2 - 8*(9-t-b*b))

    def gap(t):
        W = 4*(1-t) + Q(7,2)*t*t
        m2 = ((9-t)**2 + 80*(9-2*t) + 16*W)/81
        var = m2 - 2*a*a*(9-t) + 9*a**4
        return goal(t) - (9*a + (9-t-9*a*a)/(2*a) - var/(2*a*(a+b)**2))

    positive(gap)
    print("K >= 4 inequalities verified")

    graphs = ["", "01", "01 23", "01 12", "01 12 20", "01 23 45",
              "01 12 34", "01 12 23", "01 02 03", "5"]
    Ds = []
    for edges in graphs:
        G = [[9 if i == j else 1 for j in range(9)] for i in range(9)]
        if edges == "5":
            G[0][1] = G[1][0] = 5
        else:
            for pair in edges.split():
                i, j = map(int, pair)
                G[i][j] = G[j][i] = -3
        d, r = divmod(det(G), 2**16)
        assert not r and (isqrt(d)**2 == d) == (edges == "5")
        Ds.append(d)
    assert Ds == [4352, 3648, 3024, 3072, 1728, 2484, 2496, 2640, 2624, 3136]
    print("K <= 3 determinant quotients", Ds)

    possible = []
    for d in (0, 2):
        for e in range(-7,8,2):
            q = (2-Q(d*d,2))/4 + (7-Q(e*e,7))/8
            q += (Q(15*d*d,2)-2*d*e+2*e*e)/196
            if q == 1:
                possible.append((d,e))
    assert possible == [(0,-7),(0,7),(2,1)]
    loss = min(Q(2*1370+7*1050-270*d*d-60*d*e-28*e*e,9000) for d,e in possible)
    assert loss == Q(1453,1500)
    assert 270*28 > 30**2 and 830*854 > 14*30**2
    cost = Q(1000,1370) + Q(6000,1050) + Q(1000*(830+854),830*854-14*30**2)
    cost += Q(4*1370+6*8*1050+14*830+15*854-14*60,9000)
    upper = Q(105,100)*U + Q(32,100)*2*Q(8,15)**2
    positive(lambda t: 2*target + t/2 - cost - t*(upper-loss))
    assert (Q(1127,125)-target)*Q(5,3) > Q(282,1000)
    print("Exceptional Gram and final bound verified")


if __name__ == "__main__":
    main()
