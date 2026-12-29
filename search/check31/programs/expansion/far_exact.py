"""E4: every number in the proof of Proposition 3.93a (at most five far pairs in a ten), exactly.  Square roots are compared by squaring."""
from fractions import Fraction as Q
def lt_sqrt(rest, terms, bound):
    """rest + sum sqrt(t) < bound, by rational upper bounds of the square roots"""
    from math import isqrt
    up = lambda q: Q(isqrt(q.numerator * q.denominator * 10**24) + 1, q.denominator * 10**12)
    return rest + sum(up(Q(t)) for t in terms) < bound
f = lambda D: D * (1 - D) / (2 - D) ** 2                       # right side of (2)
# derivative numerator of f: (2-3D)(2-D): decreasing for D >= 2/3 (checked as polynomial identity on 5 points)
for D in (Q(1, 7), Q(1, 3), Q(5, 7), Q(9, 10), Q(4, 5)):
    num = (1 - 2 * D) * (2 - D) ** 2 + 2 * D * (1 - D) * (2 - D)
    assert num == (2 - 3 * D) * (2 - D)
# (3): 3R/2 + sqrt(R k c / c)/2 with R=k/9: k/6+k/6 = k/3 > 1 -> k >= 4 -> h <= 5
print("h<=5 since k/3>1 needs k>=4")
# m = number of edges, 2m <= 9+h
print("m<=7:", [(h, (9 + h) // 2) for h in range(1, 6)])
print("m=7: 14 = 9+h only for h=5, 14 mod 5 =", 14 % 5)
print("m=6,h=3: 3R/2 =", Q(3, 2) * Q(2, 3), "and d=0, but (3) needs > 1")
c = Q(5, 72)
print("m=6,h=4: 5c =", 5 * c, " disjoint needs >=", 2 * (1 - c) / 5, " path needs >=", 30 * (1 - c) / 79, 5 * c < 2 * (1 - c) / 5, 5 * c < 30 * (1 - c) / 79)
w = (Q(8, 79), Q(7, 79)); print("   path weights:", 9 * w[0] + w[1], 2 * w[0] + 9 * w[1], "right side", 2 * w[0] + 2 * w[1], "=", Q(30, 79))
# m=6, h=5: c <= 1/18
c = Q(1, 18)
print("m=6,h=5,j=2: d/c <=", (21 - 1 / c) / 5, lt_sqrt(Q(2, 3), [Q(3, 5) / 9], 1))
c = Q(2, 41)
print("       j=1: c>=2/41, c/R >=", c / Q(4, 9), " f(.81) =", f(Q(81, 100)), f(Q(81, 100)) < c / Q(4, 9), " d/c <=", (40 - 18) / Q(9),
      " 2-D <= 2/3+sqrt(22/9)/3 < 1.19:", lt_sqrt(Q(2, 3), [Q(22, 81)], Q(119, 100)))
R = Q(19, 45); c0, c1 = Q(1, 20), Q(19, 360)
print("       j=0: R <=", (4 - Q(1, 5)) / 9, " c <=", R / 8, " c/R >=", c0 / R, "> f(4/5) =", f(Q(4, 5)), " d-t <=", 4 * c1 - Q(1, 5),
      " 2-D < 6/5:", lt_sqrt(Q(3, 2) * R, [Q(1, 5), Q(2, 9) * Q(1, 90) / (4 * c0)], Q(6, 5)))
# degree bound d_B+h <= b-2 from the table
for h, b in ((1, 77), (2, 62), (3, 47), (4, 35), (5, 23)):
    print("h", h, "violation: neighbour mass >=", 1 - Q(h + 1, 9), "> bound", Q(b, 100), 1 - Q(h + 1, 9) > Q(b, 100))
# deficits used in ONE_STEP
print("two disjoint one-step pairs:", 2 * (2 - 9 * Q(4, 25)), "> 1;  double one-step + chain:", (2 - 9 * Q(73, 500)) + Q(2, 5), "> 1")
