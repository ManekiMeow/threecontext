"""Exact check of the authors' certificates behind the two rows of joint_squares.py.

1. With degrees at most four between the tens only two of the 312 profiles of a complete 3x3 block remain.
2. For both, the stored integer combination of the relations is a positive definite matrix.
3. The certificates of the three one-step tests give a contradiction.

This checks the arithmetic. The relations are derived again, with own certificates, in ../../rest/r1_own.py.
"""
import gzip
import json
import os
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal"))
import one_step
import pair_five
import three_by_four
import three_by_three


def pd(M):
    """Exact positive definiteness by symmetric elimination over the rationals."""
    M = [[Fraction(x) for x in r] for r in M]
    n = len(M)
    assert all(M[i][j] == M[j][i] for i in range(n) for j in range(n))
    for k in range(n):
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            if f:
                M[i] = [x - f * y for x, y in zip(M[i], M[k])]
    return True


# ---------------------------------------------------------------- 1. profiles of a complete 3x3 block
own = set()
for masks in combinations_with_replacement(range(7), 7):
    n = [masks.count(i) for i in range(7)] + [3]
    if any(all((h >> i & 1) == (h >> j & 1) for h in masks) for i, j in combinations(range(3), 2)):
        continue
    own.add(max(tuple(n[sum(1 << q[j] for j in range(3) if h >> j & 1)] for h in range(8)) for q in permutations(range(3))))
assert own == set(three_by_three.profiles()) and len(own) == 312
small = [n for n in own if all(3 + sum(n[h] for h in range(7) if h >> i & 1) <= 4 for i in range(3))]
print("profiles of a 3x3 block", len(own), "with row degrees at most four:", sorted(small))
data = json.loads(gzip.decompress(three_by_three.FILE.read_bytes()))
assert all(three_by_three.key(n) in data for n in small)

# ---------------------------------------------------------------- 2. the two certificates for a 3x3 block
for n in small:
    use, coeff = data[three_by_three.key(n)]
    size, eq, pos = (three_by_three.heavy if use else three_by_four.system)(n)
    cells = [(m, k) for m, k in enumerate(n) if k]
    M = [[0] * size for _ in range(size)]
    for x, row in zip(coeff, eq + pos):
        for i in range(size):
            for j in range(size):
                M[i][j] += x * row[i * size + j]
    assert all(type(x) is int for x in coeff) and all(x <= 0 for x in coeff[len(eq):]) and len(coeff) == len(eq) + len(pos)
    assert pd(M)
    print("  profile", n, "mass order used:", use, "matrix order", size, "relations", len(eq), "+", len(pos), "certificate positive definite")

# ---------------------------------------------------------------- 3. certificates of the three one-step tests
x = None
pair, triple = (1, 1, 8), (1, 1, 1, 7)
T = {
    "one side": (pair, (x, 1, 0, x), (x, 0, x, x)),
    "two supersets": (triple, (x, 0, 1, 0, 1, 0, 0, x), (x, x, 0, x, 0, x, 0, x)),
    "two subsets": (triple, (x, 0, x, 0, x, 0, x, x), (x, 0, 0, 1, 0, 1, 0, x)),
}
with gzip.open(one_step.FILE) as fh:
    certs = json.load(fh)
for (name, s), cert in zip(one_step.cases(), certs, strict=True):
    if name not in T:
        continue
    mine = pair_five.partition(*T[name])
    if name == "one side":
        mine.pos.append(25 * (mine.var("p", 0) + mine.var("p", 1)) - 4 * mine.one)
    assert mine.eq == s.eq and mine.pos == s.pos and mine.blocks == s.blocks and mine.ids == s.ids
    tot = {}
    for w, r in zip(cert["equalities"], s.eq, strict=True):
        assert type(w) is int
        for j, c in r.items():
            tot[j] = tot.get(j, 0) + w * c
    for w, r in zip(cert["nonnegative"], s.pos, strict=True):
        assert type(w) is int and w >= 0
        for j, c in r.items():
            tot[j] = tot.get(j, 0) + w * c
    for L, M in zip(cert["factors"], s.blocks, strict=True):
        n = len(M)
        assert [len(r) for r in L] == list(range(1, n + 1))
        for i in range(n):
            for j in range(n):
                q = sum(a * b for a, b in zip(L[i], L[j]))  # (L L^T)_ij
                assert M[i][j] == M[j][i]
                for v, c in M[i][j].items():
                    tot[v] = tot.get(v, 0) + q * c
    c = tot.pop(0)
    bound = 0
    names = {j: k for k, j in s.ids.items()}
    for j, v in tot.items():
        bound += abs(v) * (8 if names[j][0] == "r" else 1)
    print("  certificate", name, "constant", c, "residual bound", bound, "sum", c + bound)
    assert c + bound < 0
