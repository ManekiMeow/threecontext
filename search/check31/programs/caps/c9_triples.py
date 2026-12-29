"""C9: the three-list inequality, exhaustively; the outside version; the four-cycle inequality on random graphs.
Own definitions only."""
import random
from itertools import combinations, product
def w(sy, sz, ly, lz, m, hy, hz):
    """score of a pair with list sizes ly, lz, intersection m; hy, hz: endpoint in H (needs list size 4)"""
    if hy and hz: return max(-2, min(4, 3 * m - 5))
    if hy or hz:
        k = lz if hy else ly
        return (2 * m >= k) + (2 * m > k)
    return 0
# (1) all triples of subsets of 7 points, described by the 8 cell counts (sum 7, cell 0 = in none of the lists)
def comps(n, k):
    if k == 1: yield (n,); return
    for i in range(n + 1):
        for r in comps(n - i, k - 1): yield (i,) + r
worst, cases, eq = 99, 0, 0
for c in comps(7, 8):
    size = [sum(c[t] for t in range(8) if t >> i & 1) for i in range(3)]
    inter = {(i, j): sum(c[t] for t in range(8) if t >> i & 1 and t >> j & 1) for i, j in combinations(range(3), 2)}
    for H in product((0, 1), repeat=3):
        if any(h and size[i] != 4 for i, h in enumerate(H)): continue
        s = sum(w(None, None, size[i], size[j], inter[i, j], H[i], H[j]) for i, j in combinations(range(3), 2))
        cases += 1; eq += s == 0
        worst = min(worst, s)
print("three lists in seven points: cases", cases, "smallest sum", worst, "attained", eq)
assert worst == 0
# eight points would not suffice
bad = 0
for c in comps(8, 8):
    size = [sum(c[t] for t in range(8) if t >> i & 1) for i in range(3)]
    inter = {(i, j): sum(c[t] for t in range(8) if t >> i & 1 and t >> j & 1) for i, j in combinations(range(3), 2)}
    if size == [4, 4, 4]:
        s = sum(w(0, 0, 4, 4, inter[p], 1, 1) for p in inter); bad = min(bad, s)
print("eight points: smallest sum", bad, "(so the hypothesis |C - N_C(i)| <= 7 is needed)")
# (2) sum over the pairs of a set R of d >= 3 events, all lists in the 10-e points outside N_C(i), e >= 3;
#     outside version: only pairs missed by a fixed v in C.  Random families, sizes 1..7, d = 3..5, and exhaustive over v.
random.seed(1)
low = lowv = 99
for t in range(60000):
    e = random.choice((3, 3, 3, 4, 5)); avail = list(range(e, 10)); d = random.choice((3, 4, 5))
    L = []
    for _ in range(d):
        k = random.choice((3, 4, 4, 4, 4, 5)); k = min(k, len(avail)); L.append(frozenset(random.sample(avail, k)))
    H = [len(x) == 4 and random.random() < .8 for x in L]
    sc = {(i, j): w(0, 0, len(L[i]), len(L[j]), len(L[i] & L[j]), H[i], H[j]) for i, j in combinations(range(d), 2)}
    low = min(low, sum(sc.values()))
    for v in range(10):
        lowv = min(lowv, sum(s for (i, j), s in sc.items() if v not in L[i] | L[j]))
print("families R with d = 3..5: smallest sum", low, " smallest sum over the pairs missed by v", lowv)
assert low >= 0 and lowv >= 0
# exhaustive for the outside version with d = 3 lists of size 4 in 7 points (up to the first list)
P = [frozenset(c) for c in combinations(range(7), 4)]
m3 = 99
for a in P[:1]:
    for b in P:
        for c in P:
            L = (a, b, c)
            for v in range(8):      # v = 7: an event of N_C(i)
                m3 = min(m3, sum(w(0, 0, 4, 4, len(L[i] & L[j]), 1, 1) for i, j in combinations(range(3), 2) if v not in L[i] | L[j]))
print("three lists of size four, every v: smallest sum", m3); assert m3 >= 0
# (3) four-cycles: on random triangle-free graphs with random weights D >= 0
random.seed(2)
def rnd(a, b, c):
    n = a + b + c; col = [0] * a + [1] * b + [2] * c; N = [set() for _ in range(n)]
    e = [(i, j) for i in range(n) for j in range(i) if col[i] != col[j]]; random.shuffle(e)
    for i, j in e:
        if not N[i] & N[j]: N[i].add(j); N[j].add(i)
    return N
minslack = 99
for t in range(300):
    a, b, c = random.choice(((10, 10, 11), (10, 11, 10), (11, 10, 10)))
    N = rnd(a, b, c); A, B, C = range(a), range(a, a + b), range(a + b, a + b + c); C = set(C)
    D = {v: random.random() for v in C}; S = lambda X: sum(D[v] for v in X)
    left = right = direct = 0
    for y, z in combinations(A, 2):
        m = len(N[y] & N[z] & set(B)); left += m * (m - 1) / 2 * S((N[y] | N[z]) & C)
    for i, j in combinations(B, 2):
        m = len(N[i] & N[j] & set(A)); right += m * (m - 1) / 2 * (S(C) - S((N[i] | N[j]) & C))
    for y, z in combinations(A, 2):
        for i, j in combinations(N[y] & N[z] & set(B), 2):
            assert not (N[y] | N[z]) & (N[i] | N[j]) & C
            direct += S(C - N[y] - N[z] - N[i] - N[j])
    assert abs(right - left - direct) < 1e-9 * (1 + right); minslack = min(minslack, right - left)
print("four-cycles: right - left = sum over the cycles of D(missed events) on 300 graphs, smallest", round(minslack, 3))
