"""E3, the combinatorial step.  Own exhaustive control of the claim: in a maximal triangle-free setting (inclusion on one
side reverses on the other, no equal lists) two one-step pairs that share an event x fall under the tests 3-7.
Enumerate the possible contents (0, 1, 2 = 'at least two' elements) of the 7 non-empty masks on both sides for three events."""
from itertools import product
W = [(0, 1, 2)] * 7                      # masks 1..7
def sets(v):
    """relations between the three lists on one side: diff[i][j] = |N(i) minus N(j)| truncated at 2"""
    d = [[0] * 3 for _ in range(3)]
    for m in range(1, 8):
        for i in range(3):
            for j in range(3):
                if m >> i & 1 and not m >> j & 1:
                    d[i][j] = min(2, d[i][j] + v[m - 1])
    return tuple(map(tuple, d))
sides = {}
for v in product(*W):
    sides.setdefault(sets(v), []).append(v)
def comparable(d, i, j):
    return d[i][j] == 0 or d[j][i] == 0
tests = {                                # allowed masks with counts (None = any), B side and C side, bits 1,2,4 = x,y,z of the test
    "chain": ({4: None, 6: 1, 7: None}, {1: None, 3: None, 7: None}),
    "reversed chain": ({4: None, 6: None, 7: None}, {1: 1, 3: None, 7: None}),
    "two supersets": ({2: 1, 4: 1, 7: None}, {1: None, 3: None, 5: None, 7: None}),
    "two subsets": ({2: None, 4: None, 6: None, 7: None}, {3: 1, 5: 1, 7: None}),
    "without singleton 1": ({2: 1, 4: None, 7: None}, {3: None, 5: None, 7: None}),
}
from itertools import permutations
def fits(v, tab, p):
    for m in range(1, 8):
        w = sum(1 << p[i] for i in range(3) if m >> i & 1)
        k = v[m - 1]
        if w not in tab:
            if k: return False
        elif tab[w] is not None and k != tab[w]:
            return False
    return True
cover = {k: set() for k in tests}
FIT = {}
for name, (L, Rr) in tests.items():
    for p in permutations(range(3)):
        FIT[name, p, 0] = ({v for v in product(*W) if fits(v, L, p)}, {v for v in product(*W) if fits(v, Rr, p)})
        FIT[name, p, 1] = (FIT[name, p, 0][1], FIT[name, p, 0][0])
total = bad = 0
used = {}
for d1, V1 in sides.items():
    for d2, V2 in sides.items():
        # no equal lists; inclusion reverses
        if any((d1[i][j] == 0) != (d2[j][i] == 0) for i in range(3) for j in range(3) if i != j):
            continue
        if any(d1[i][j] == 0 == d1[j][i] for i, j in ((0, 1), (0, 2), (1, 2))):
            continue
        one = [(i, j) for i, j in ((0, 1), (0, 2), (1, 2))
               if any(sorted((d[i][j], d[j][i])) == [0, 1] for d in (d1, d2))]
        if len(one) < 2:
            continue
        for v1 in V1:
            for v2 in V2:
                total += 1
                hit = next((k for k, (a, b) in FIT.items() if v1 in a and v2 in b), None)
                if hit is None:
                    bad += 1
                else:
                    used[hit[0]] = used.get(hit[0], 0) + 1
print("configurations of three events with at least two one-step pairs:", total, " not covered by a test:", bad, " covered by:", used)
