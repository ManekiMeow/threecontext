"""Own exact scalar comparisons for: floor p > 1/50 in a ten facing a ten, and largest principal
cosine < 4999/5000 between two tens (my own derivation of every displayed inequality)."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
N = 10**14
def up(x): x = F(x); return F(isqrt(x.numerator*N*N//x.denominator)+1, N)
def lo(x): x = F(x); return F(isqrt(x.numerator*N*N//x.denominator), N)
out = []
def T(name, c): out.append(bool(c)); print("ok  " if c else "FAIL", name)
def det(M):
    M = [[F(x) for x in r] for r in M]; n = len(M); d = F(1)
    for i in range(n):
        k = next((r for r in range(i, n) if M[r][i]), None)
        if k is None: return F(0)
        if k != i: M[i], M[k] = M[k], M[i]; d = -d
        d *= M[i][i]
        for r in range(i+1, n):
            c = M[r][i]/M[i][i]; M[r] = [x-c*y for x, y in zip(M[r], M[i])]
    return d
# --- floor 1/50: Grams of nine even columns with total excess weight <= 3
pairs = list(combinations(range(9), 2)); seen = {}
def gram(ch):
    G = [[9 if i == j else 1 for j in range(9)] for i in range(9)]
    for (i, j), v in ch: G[i][j] = G[j][i] = v
    return G
squares = []
for r in range(4):
    for es in combinations(pairs, r):
        deg = {}
        for i, j in es: deg[i] = deg.get(i, 0)+1; deg[j] = deg.get(j, 0)+1
        key = (r, tuple(sorted(deg.values())), tuple(sorted(tuple(sorted((deg[i], deg[j]))) for i, j in es)))
        if key in seen: continue
        seen[key] = 1; d = det(gram([(e, -3) for e in es])); q = isqrt(int(d))
        if q*q == d: squares.append((key, d))
d = det(gram([((0, 1), 5)])); q = isqrt(int(d))
T(f"-3 graphs with <=3 edges: {len(seen)} classes, none a square", not squares and len(seen) == 9)
T("single +5 is a square", q*q == d)
vals = [F(K)-F(1, 2)-D+F((10+D)*D, 4*K) for K, D in ((8, 4), (9, 5), (10, 7))]
T(f"second moment values {vals}", min(vals) == F(21, 4) and all(10+D <= 2*K for K, D in ((8, 4), (9, 5), (10, 7))))
a, b = F(47, 50), F(7, 5)
T("nuclear norm, large singular value", b+up(8*(9-b*b)) < F(1781, 200))
T("nuclear norm, quadratic bound", 9*a+9*(1-a*a)/(2*a)-(F(28, 27)+9*(1-a*a)**2)/(2*a*(a+b)**2) < F(1781, 200))
T("floor 2413/120000 > 1/50", (1-(F(1781, 200)-8)**2)/9 == F(2413, 120000) and F(2413, 120000) > F(1, 50))
# --- largest cosine
e, t, f = F(1, 5000), F(283, 10000), F(41, 1000)
T("t > 2 sqrt e0", t*t > 4*e); T("|F| bound", (t*(2+t))**2 < 2*f*f)
cap = lambda m: F(0) if m == 0 else up(F(m+8, 9))+(m-1)*up(F(8, 9))
T("five missed events", all(1-(cap(m)+cap(5-m)-4)**2 > F(15, 100)**2 and cap(m)+cap(5-m) > 4 for m in range(6)))
T("degree >=6", 2*F(1, 50) > F(3, 100)); T("upper .03", 5*e+t*up(1+4*e) < F(3, 100))
T("degree five", F(1, 50)+(F(15, 100)-t)**2*(F(85, 100)-t)**2 > F(3, 100) and F(85, 100)**2 < 1-9*F(3, 100))
for K, l, U in ((1, F(130, 1000), F(283, 10000)), (2, F(90, 1000), F(200, 10000)), (4, F(64, 1000), F(142, 10000))):
    x, y, z = F(473, 1000), F(83, 100), F(142, 100)
    ok = U*U >= 4*e/K and x*x >= F(2, 9)+F(4, 3)*U*U and 2*x*y >= F(7, 9) and 2*x*z >= F(4, 3)
    g = (lo(l)-t)**2-e; c = l/9-U*U-x*U; J = l/9+y*U
    m = c+g*U*U-(2*g*U+z*U*U)**2/(4*(g-J)); T(f"high row K={K} margin {float(m):.2e}", ok and lo(l) > t and g > J and m > 0)
L, L2 = F(13, 100), F(9, 100)
T("k<=4", 5*(1-L) > 4); T("deg 1,2 impossible", 1-F(9, 25) > L and 1-9*F(2209, 23425) > L)
T("missed events meet", lo(1-L)/9 > (up(L)+t)**2/2+f/3)
m = lo((1-L)*(2-L))/9-(up(L)+t)*(up(L2)+t)-f/3; T(f"one of two high rows, margin {float(m):.2e}", m > 0)
for n, l0, l1 in ((5, 0, 110), (5, 110, 130), (4, 0, 90), (3, 0, 64)):
    w, l = (2+F(l0, 1000))/9, F(l1, 1000); m = lo((n-l)*w/9)-(up(l)+t)*up(1-w)-f/3
    T(f"triples n={n} margin {float(m):.4f}", m > 0)
T("(4999/5000)^2 < 9997/10000", F(4999, 5000)**2 < F(9997, 10000))
print("all", all(out), len(out))
