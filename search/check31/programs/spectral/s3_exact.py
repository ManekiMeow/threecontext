"""S3. Largest principal cosine off the state between two tens < 4999/5000 when all degrees between the tens are 3, 4 or 5 in a
triangle-free extension. Exact scalars for (A) the floor p > 1/50, (B) the cosine argument, (C) the exclusion of a cubic pair.
Written from my own derivation (report.md, S3)."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
import sys
S = 10**15
def up(x): x = F(x); return F(isqrt(x.numerator*S*S//x.denominator)+1, S)
def lo(x): x = F(x); return F(isqrt(x.numerator*S*S//x.denominator), S)
OK = []
def T(n, c, *note): OK.append(bool(c)); print("ok  " if c else "FAIL", n, *[f"{float(z):.6g}" for z in note])
def det(M):
    M = [list(map(F, r)) for r in M]; n = len(M); d = F(1)
    for i in range(n):
        k = next((r for r in range(i, n) if M[r][i]), None)
        if k is None: return F(0)
        if k != i: M[i], M[k] = M[k], M[i]; d = -d
        d *= M[i][i]
        for r in range(i+1, n):
            c = M[r][i]/M[i][i]; M[r] = [x-c*y for x, y in zip(M[r], M[i])]
    return d
print("-- (A) floor for every event of two tens")
def gram(ch):
    G = [[9 if i == j else 1 for j in range(9)] for i in range(9)]
    for (i, j), v in ch: G[i][j] = G[j][i] = v
    return G
reps = {"none": [], "one": [(0, 1)], "2 disjoint": [(0, 1), (2, 3)], "path2": [(0, 1), (1, 2)], "3 disjoint": [(0, 1), (2, 3), (4, 5)],
        "path2+edge": [(0, 1), (1, 2), (3, 4)], "path3": [(0, 1), (1, 2), (2, 3)], "star3": [(0, 1), (0, 2), (0, 3)], "triangle": [(0, 1), (1, 2), (0, 2)]}
dets = {k: int(det(gram([(e, -3) for e in v]))) for k, v in reps.items()}; five = int(det(gram([((0, 1), 5)])))
T("no square determinant with <=3 entries -3", all(isqrt(d)**2 != d for d in dets.values())); print("    ", dets)
T(f"one entry +5: {five} = {isqrt(five)}^2", isqrt(five)**2 == five)
# all graphs with <=3 edges fall in the nine classes: degree data
cls = set()
for r in range(4):
    for es in combinations(list(combinations(range(9), 2)), r):
        d = {}
        for i, j in es: d[i] = d.get(i, 0)+1; d[j] = d.get(j, 0)+1
        cls.add((r, tuple(sorted(d.values())), tuple(sorted(tuple(sorted((d[i], d[j]))) for i, j in es))))
T("nine classes of graphs with <=3 edges", len(cls) == 9 == len(reps))
T("K >= 8: 900+16K >= 900+2*16*4", F(2*16*4, 16) == 8 and min(a*(a-1)//2+(9-a)*(8-a)//2 for a in range(10)) == 16)
T("K-d=3 forces d>=7: 9 <= 9/8+d+1", F(9)-F(9, 8)-1 > 6)
vals = [K-F(1, 2)-D+F((10+D)*D, 4*K) for K, D in ((8, 4), (9, 5), (10, 7))]
T("second moment minimum 21/4 -> 28/27", min(vals) == F(21, 4) and F(16, 81)*F(21, 4) == F(28, 27) and all(10+D <= 2*K for K, D in ((8, 4), (9, 5), (10, 7))), *vals)
a, b, nu = F(47, 50), F(7, 5), F(1781, 200)
T("nuclear norm, largest singular value >= 7/5", b+up(8*(9-b*b)) < nu, b+up(8*(9-b*b)))
x = 9*a+9*(1-a*a)/(2*a)-(F(28, 27)+9*(1-a*a)**2)/(2*a*(a+b)**2)
T("nuclear norm, otherwise", x < nu, x)
p0 = (1-(nu-8)**2)/9; T("floor (1-.905^2)/9 = 2413/120000 > 1/50", p0 == F(2413, 120000) and p0 > F(1, 50), p0)
print("-- (B) cosine")
e, t, fm = F(1, 5000), F(283, 10000), F(41, 1000)
T("t > 2 sqrt e0, t(2+t) < .041 sqrt2", t*t > 4*e and (t*(2+t))**2 < 2*fm**2)
cap = lambda m: F(0) if m == 0 else up(F(m+8, 9))+(m-1)*up(F(8, 9))
T("five missed events have deficit > .15^2", all(cap(m)+cap(5-m) < 5 and 1-(cap(m)+cap(5-m)-4)**2 > F(15, 100)**2 for m in range(6)), min(1-(cap(m)+cap(5-m)-4)**2 for m in range(6)))
rhs = 5*e+t*up(1+4*e)
T("degree 5: p+gamma alpha > 1/50+(.15-t)^2(.85-t)^2 > 5e0+t sqrt(1+4e0)", F(1, 50)+(F(15, 100)-t)**2*(F(85, 100)-t)**2 > rhs and 1-9*rhs > F(85, 100)**2, F(1, 50)+(F(15, 100)-t)**2*(F(85, 100)-t)**2, rhs)
for K, l, U in ((1, F(13, 100), F(283, 10000)), (2, F(9, 100), F(2, 100)), (4, F(64, 1000), F(142, 10000))):
    X, Y, Z = F(473, 1000), F(83, 100), F(142, 100)
    pre = U*U >= 4*e/K and X*X >= F(2, 9)+F(4, 3)*U*U and 2*X*Y >= F(7, 9) and 2*X*Z >= F(4, 3)
    g = (lo(l)-t)**2-e; c = l/9-U*U-X*U; J = l/9+Y*U; m = c+g*U*U-(2*g*U+Z*U*U)**2/(4*(g-J))
    T(f"high row, E<=4e0/{K}: missed deficit < {float(l)}; margin", pre and lo(l) > t and g > J and m > 0, m)
L1, L2 = F(13, 100), F(9, 100)
T("at most 4 high rows: 5*.87 > 4", 5*(1-L1) > 4)
m = lo(1-L1)/9-(up(L1)+t)**2/2-fm/3; T("missed events meet pairwise; margin", m > 0, m)
m = lo((1-L1)*(2-L1))/9-(up(L1)+t)*(up(L2)+t)-fm/3; T("degree-3 event at exactly one of two high rows impossible; margin", m > 0, m)
for n, l0, l1 in ((5, 0, 110), (5, 110, 130), (4, 0, 90), (3, 0, 64)):
    w, l = (2+F(l0, 1000))/9, F(l1, 1000); m = lo((n-l)*w/9)-(up(l)+t)*up(1-w)-fm/3; T(f"n={n}, {l0/1000}<=L<={l1/1000}; margin", m > 0, m)
T("s < 4999/5000 gives s^2 < 9997/10000", F(4999, 5000)**2 < F(9997, 10000), F(4999, 5000)**2)
print("-- (C) no cubic pair")
def nine(m, bb, aa): s = 2*m; return 2*s-F(7*aa, 2)+F(26*(s-aa)**2, 63)-F(22*bb, 21)+F(23*aa*aa, 42)
T("m>=5: 29/9 at s=10, increasing", nine(5, 30, 3) == F(29, 9) and all(nine(m, 6*m, 3) > 0 for m in range(5, 16)))
T("m=4,3,2 without common vertex", (nine(4, 18, 3), nine(3, 12, 2), nine(2, 4, 1)) == (F(17, 9), F(11, 9), F(32, 7)))
T("stars", 2*F(35, 43)-5*F(28, 93) > 0 and 3*F(35, 43)-6*F(7, 20) > 0 and F(35, 43)-3*F(7, 33) > 0)
# support: the statement of part (C) on every twin-free cubic pair of the predecessor's enumeration, with the exact D_i
rows = [list(map(int, l.split())) for l in open(sys.argv[1])]; surv = []; rep = 0
for R in rows:
    H = [[r >> j & 1 for j in range(10)] for r in R]; assert all(sum(r) == 3 for r in H) and all(sum(c) == 3 for c in zip(*H))
    good = True
    for M in (H, [list(c) for c in zip(*H)]):
        assert len(set(map(tuple, M))) == 10
        G = [[(2 if i == k else 0)+1-sum(x*y for x, y in zip(M[i], M[k])) for k in range(10)] for i in range(10)]
        G2 = [[sum(G[i][l]*G[l][k] for l in range(10)) for k in range(10)] for i in range(10)]
        l = []
        for i in range(10):
            r = G[i].count(-1); g3 = sum(G2[i][k]*G[k][i] for k in range(10)); D = F(26, 7)+F(10*r, 7)-F(20*r*r, 21)-F(g3, 2)
            assert D >= 2+2*r; l.append(F(26, 7)*(1+r)**2/D-1)
        if any(-1 in g for g in G): rep += 1; assert sum(l)-max(l) > 0; good = False
        else: assert min(l) >= 0; good &= max(l) == 0
    if good: surv.append(R)
print("   ", len(rows), "twin-free cubic pairs;", rep, "sides with a repeated pair, all with positive nine-sum;", len(surv), "survivors of the inequality")
def petersen(R, side):
    H = [[r >> j & 1 for j in range(10)] for r in R]; H = H if side == 0 else [list(c) for c in zip(*H)]
    G = [[(2 if i == k else 0)+1-sum(x*y for x, y in zip(H[i], H[k])) for k in range(10)] for i in range(10)]
    G2 = [[sum(G[i][l]*G[l][k] for l in range(10)) for k in range(10)] for i in range(10)]
    return all(G2[i][k]+G[i][k] == (2 if i == k else 0)+1 for i in range(10) for k in range(10)), G
good = [R for R in surv if petersen(R, 0)[0]]
T(f"survivors with G^2+G=2I+J: {len(good)}", len(good) >= 1)
T("(5+x)^2(2-x)-36 = -(x-1)(x+2)(x+7)", all((5+x)**2*(2-x)-36 == -(x-1)*(x+2)*(x+7) for x in range(-4, 5)))
# T = support of a third event: K[T,T] = (J+G-4I)/9 singular without positive eigenvalue only for independent four-sets
G = petersen(good[0], 0)[1]; bad = []
for k in range(1, 11):
    for Tt in combinations(range(10), k):
        ed = sum(G[i][j] for i, j in combinations(Tt, 2)); av = F(k*k+2*ed, k)
        if av > 4: continue                                   # J+G has an eigenvalue above 4: positive eigenvalue
        M = [[1+G[i][j]-(4 if i == j else 0) for j in Tt] for i in Tt]
        if det(M) == 0: bad.append((k, ed))
T(f"possible supports {sorted(set(bad))}: no edge of G covered", set(bad) == {(4, 0)})
print("ALL", all(OK), len(OK))
