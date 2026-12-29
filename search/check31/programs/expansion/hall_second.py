"""E1, second proof for the cases that matter at degrees 3..5.
(a) which complements (v,m) with v+m<=10 are really excluded by strict expansion in the pair list (all other conditions imposed)?
(b) the size-free form of the audited proof for a cover of three columns (facts.md 10.4): exact expansion with symbols
    d,u,c,h,t (t=t_r) and K = number of neighbours of r in U."""
from fractions import Fraction as Q
from itertools import permutations, product
from collections import Counter, defaultdict

# (a)
need = Counter(); root = Counter(); types = set()
for a, b, c in set(permutations((10, 10, 11))):
    for i in range(3, 6):
        for j in range(3, 6):
            if i + j > b + c - 11:
                root[(b - i, c - j)] += 1
    T = [(i, j) for i in range(3, 6) for j in range(3, 6) if i + j <= b + c - 11]
    for (i1, i2), (j1, j2) in product(T, T):
        for h1 in range(min(i1, j1) + 1):
            for h2 in range(min(i2, j2) + 1):
                x1, y1, x2, y2 = i1 - h1, j1 - h1, i2 - h2, j2 - h2
                u1, u2 = i1 + j1 - h1, i2 + j2 - h2
                if u1 > b or u2 > c or x1 + y1 == 0 or x2 + y2 == 0 or (x1 == 0) != (y2 == 0) or (y1 == 0) != (x2 == 0):
                    continue
                if h2 and b - u1 < 3 + (h2 > 1) or h1 and c - u2 < 3 + (h1 > 1):
                    continue
                if h2 and u1 + h2 > b + c - 11:
                    need[tuple(sorted((b - u1, c - h2)))] += 1; types.add((a, b, c, i1, i2, j1, j2, h1, h2))
                if h1 and u2 + h1 > b + c - 11:
                    need[tuple(sorted((c - u2, b - h1)))] += 1; types.add((a, b, c, i1, i2, j1, j2, h1, h2))
print("roots: complements (v,m) excluded by strictness:", dict(root))
print("pairs: complements (v,m) excluded by strictness:", dict(need), "ordered types:", len(types))
for x in sorted(types)[:40]:
    print("    sizes", x[:3], "degrees", x[3:5], x[5:7], "common", x[7:])


# (b) linear forms in 1,d,u,c,h,t
def F(**k):
    return defaultdict(Q, {a: Q(b) for a, b in k.items()})
def add(*terms):
    out = defaultdict(Q)
    for w, f in terms:
        for k, v in f.items():
            out[k] += Q(w) * v
    return {k: v for k, v in out.items() if v}
one, d, u, c, h, t = (F(**{k: 1}) for k in ("one", "d", "u", "c", "h", "t"))
kap = min(Q((21 - 8 * k) ** 2, 63 * k) for k in range(1, 8))
print("kappa(7,5/3) =", kap)
a = Q(5, 3); D, U, C = add((9, one), (-1, u)), add((9, one), (-1, d)), add((9, one), (-1, d), (-1, u), (1, c))
I104 = add((9 * a * a, one), (2 * a - 1 - kap, D), (7 - 6 * a, U), (-4, C))
print("(10.4)  0 <=", {k: str(v) for k, v in I104.items()})
I105 = add((1, d), (1, t), (-3, one))
for K in (1, 2, 3):
    al, be, ga, se = Q(6, 31), Q(3, 10), Q(1, 16), 3 - 2 * K
    # S1 = sum_U |V_i - al psi - be X - ga e_i f_r|^2 ; |V_i|^2 sums to u, [V_i,psi] to 3u, [V_i,X] to 2c+d, e_i[V_i,f_r] to h
    S1 = add((1, u), (27 * al * al, one), (3 * be * be, d), (3 * ga * ga, t), (6 * al * be, d), (2 * al * ga * se, t),
             (-6 * al, u), (-2 * be, add((2, c), (1, d))), (-2 * ga, h))
    # S2 = |psi - 2X - x f_r - y Q|^2 ; |Q|^2=u, [Q,psi]=u, [Q,X]=2c-d, [Q,f_r]=h, [X,f_r]=0
    x, y = Q(10, 33), Q(11, 6)
    S2 = add((9, one), (4, d), (x * x, t), (y * y, u), (-4, d), (-2 * x, t), (-2 * y, u), (4 * y, add((2, c), (-1, d))), (2 * x * y, h))
    tot = add((1, I104), (Q(4, 21), I105), (Q(80, 9), S1), (1, S2))
    print("K", K, "sum of four nonnegative terms =", {k: str(v) for k, v in tot.items()},
          " negative since d<=u:", tot.get("one", 0) < 0 and tot["d"] + tot["u"] < 0 and tot["u"] < 0 and tot["t"] < 0 and not {"c", "h"} & set(tot))
# case 2: no event outside S meets U: X=Y, 3u >= |2PY+Y|^2 = u+8c, c=|PY|^2 >= d^2/9  ->  d <= 9/4, then (10.4) with c >= d^2/9
g = lambda d: I104["one"] + (I104["d"] + I104["u"]) * d - 4 * d * d / 9
print("case 2 at d=9/4:", g(Q(9, 4)), " derivative there:", I104["d"] + I104["u"] - Q(8, 9) * Q(9, 4), "> 0")
