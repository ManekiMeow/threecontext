"""Inputs of joint_squares.py: the 3x3 block with degrees at most four and the one-step inclusions.

1. Reduction: with degrees at most four between the tens only two of the 312 profiles of a complete 3x3 block remain.
2. The linear relations of three_by_four.system (+ heavy) and of pair_five.partition are evaluated on formal data
   (random triangle-free graphs with the prescribed list pattern) and compared with direct values.
3. The integer certificates that are needed are checked with own exact arithmetic.
"""
import gzip
import json
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import numpy as np
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.path.insert(0, R)
sys.path.insert(0, ".")
import evalstate as ev
import one_step
import pair_five
import three_by_four
import three_by_three
import unequal

A, B, C = ev.CTX
rng = np.random.default_rng(77)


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


def connected(N, x, y):
    left = set(x) | set(y)
    todo = [x[0]]
    seen = {x[0]}
    while todo:
        i = todo.pop()
        for j in N[i]:
            if j in left and j not in seen:
                seen.add(j)
                todo.append(j)
    return seen == left


def graph(marks, bmask, cmask):
    """Triangle-free graph, marked rows 0..k-1 of A with the lists given by masks, everything else random."""
    k = marks
    while True:
        N = [set() for _ in range(31)]

        def link(i, j):
            N[i].add(j)
            N[j].add(i)

        bm = list(bmask)
        cm = list(cmask)
        for b, m in zip(B, bm):
            for i in range(k):
                if m >> i & 1:
                    link(i, b)
        for c, m in zip(C, cm):
            for i in range(k):
                if m >> i & 1:
                    link(i, c)
        if any(N[i] & N[j] & set(range(k)) for i in B for j in N[i] if j in C):
            continue
        # repeatedly raise the smallest degree by a random allowed edge that does not touch a marked row
        ctx = (A, B, C)
        fixed = set(range(k))
        steps = 0
        while steps < 400:
            steps += 1
            low = [(len(N[i] & set(ctx[t])), rng.random(), i, t) for s0 in range(3) for i in ctx[s0] if i not in fixed
                   for t in range(3) if t != s0]
            done = True
            for deg, _, i, t in sorted(low):
                if deg >= 3:
                    break
                can = [j for j in ctx[t] if j not in fixed and j not in N[i] and not N[i] & N[j]]
                if can:
                    link(i, int(rng.choice(can)))
                    done = False
                    break
            if done:
                break
        if all(connected(N, x, y) for x, y in ((A, B), (A, C), (B, C))):
            assert not any(N[i] & N[j] for i in range(31) for j in N[i])
            return N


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
# column side: the block seen from the other ten needs nothing more, one heavier side suffices

# ---------------------------------------------------------------- 2a. the system of three_by_four on formal data
count = 0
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
    for _ in range(8):
        while True:
            cm = [int(rng.integers(0, 7)) for _ in C]
            if all(sum(m >> i & 1 for m in cm) >= 2 for i in range(3)):
                break
        bm = [m for m, k in cells for _ in range(k)]
        N = graph(3, bm, cm)
        p, W = ev.weights(N, rng)
        D = ev.Data(N, p, W)
        psi = D.summed(A)
        vec = [psi]
        for x in range(3):
            f = D.I[x]
            vec += [f, D.P[1] @ f, D.P[2] @ f]
        X = [D.I[x] for x in range(3)]
        F = []
        for m, k in cells:
            f = D.summed([b for b, mm in zip(B, bm) if mm == m])
            F.append((f, k))
            vec += [f, D.P[0] @ f, D.P[2] @ f]
        Vv = np.array(vec)
        G = Vv @ W @ Vv.T

        def val(row):
            return float(np.dot(np.array(row, float), G.reshape(-1)))

        for row in eq:
            count += 1
            assert abs(val(row)) < 1e-9 * (1 + np.abs(row).sum())
        want = []
        for side, items in (((1, 2), [(f, 1) for f in X]), ((0, 2), F)):
            for f, k in items:
                q = D.dot(f, f)
                want += [2 * q, 2 * (k - 9 * q)]
                if k > 1:
                    want.append(2 * ((k - 1) * q - 8 * D.dot(D.P[side[0]] @ f, D.P[side[1]] @ f)))
        r = psi - sum(X)
        q = D.dot(r, r)
        want += [2 * (6 * q - 8 * D.dot(D.P[1] @ r, D.P[2] @ r)), 2 * (7 - 9 * q)]
        if use:
            want.append(2 * D.dot(psi, sum(X) - F[-1][0]))
        assert len(want) == len(pos)
        for row, w in zip(pos, want):
            count += 1
            assert abs(val(row) - w) < 1e-9 * (1 + abs(w)), (val(row), w)
    print("  profile", n, "mass order used:", use, "matrix order", size, "relations", len(eq), "+", len(pos), "certificate positive definite")
print("three-by-three relations compared", count)

# ---------------------------------------------------------------- 2b. the partition system on formal data
count = 0


def direct(D, rows, left, right, bm, cm, s):
    k = len(rows) - 1
    masks = [1 << i for i in range(k)] + [0] + list(range(1 << k)) * 2
    n = list(rows) + list(left) + list(right)
    member = [[i] for i in range(k)] + [list(A[k:])]
    member += [[b for b, m in zip(B, bm) if m == h] for h in range(1 << k)]
    member += [[c for c, m in zip(C, cm) if m == h] for h in range(1 << k)]
    color = [0] * (k + 1) + [1] * (1 << k) + [2] * (1 << k)
    for g, h in enumerate(n):
        assert h is None or h == len(member[g])
    f = [D.summed(m) for m in member]
    p = [D.dot(v, v) for v in f]

    def proj(g, i):
        return f[i] if g == i else D.part(member[g], f[i])

    V = {0: 1.0}
    for name, j in s.ids.items():
        if name[0] == "p":
            V[j] = p[name[1]]
        elif name[0] == "g":
            (i, g), (l, t) = name[1:]
            V[j] = D.dot(proj(g, i), proj(t, l))
        elif name[0] == "r":
            i, g = name[1:]
            V[j] = p[i] * sum(D.dot(D.part(member[g], D.I[e]), D.part(member[g], D.I[e])) / D.p[e] for e in member[i])
        else:
            assert name[0] == "moment" and j == 0
    return V, member, color, n, f, p, proj


def check_partition(name, build, marks, bmasks, cmasks):
    global count
    old = unequal.Bank.dedup
    unequal.Bank.dedup = lambda self: None
    try:
        s = build()
    finally:
        unequal.Bank.dedup = old
    rows, left, right = s.audit
    for bm, cm in zip(bmasks, cmasks):
        N = graph(marks, bm, cm)
        p0, W = ev.weights(N, rng)
        D = ev.Data(N, p0, W)
        V, member, color, n, f, p, proj = direct(D, rows, left, right, bm, cm, s)

        def val(form):
            return sum(c * V[j] for j, c in form.items())

        for r in s.eq:
            count += 1
            assert abs(val(r)) < 1e-9, (name, val(r))
        groups = [g for g in range(len(n)) if n[g] != 0]
        want = []
        for g in groups:
            if n[g]:
                want += [p[g], n[g] - 9 * p[g]]
        for col in range(3):
            gs = [g for g in groups if color[g] == col and n[g] is not None]
            h, t = [c for c in range(3) if c != col]
            for size in range(2, len(gs) + 1):
                for U in combinations(gs, size):
                    v = sum(f[g] for g in U)
                    want.append((sum(n[g] for g in U) - 1) * D.dot(v, v) - 8 * D.dot(D.P[h] @ v, D.P[t] @ v))
        have = sorted(val(r) for r in s.pos)
        assert len(have) == len(want)
        for x, y in zip(have, sorted(want)):
            count += 1
            assert abs(x - y) < 1e-9 * (1 + abs(y)), (name, x, y)
        # blocks: Gram of the projected group vectors, and the entrywise Cauchy matrices
        k = marks

        def contact(g, t):
            if color[g] == color[t]:
                return False
            return any(j in D.N[i] for i in member[g] for j in member[t])

        nodes = [(g, g) for g in groups]
        order = s.nodes
        vec = [proj(t, g) for g, t in order]
        M = s.blocks[0]
        assert len(M) == len(order)
        for a in range(len(order)):
            for b in range(a + 1):
                count += 1
                assert abs(val(M[a][b]) - D.dot(vec[a], vec[b])) < 1e-9, (name, order[a], order[b])
        rest = s.blocks[1:]
        big = [g for g in groups if n[g] not in (None, 1)]
        assert len(rest) == len(big)
        for g, M in zip(big, rest):
            labels = [g] + [t for a, t in order if a == g and t != g]
            assert len(M) == len(labels)

            def part(t, v):
                return v if t == g else D.part(member[t], v)

            for a, x in enumerate(labels):
                for b, y in enumerate(labels):
                    w = p[g] * sum(D.dot(part(x, D.I[e]), part(y, D.I[e])) / D.p[e] for e in member[g]) - D.dot(part(x, f[g]), part(y, f[g]))
                    count += 1
                    assert abs(val(M[a][b]) - w) < 1e-9, (name, g, x, y)


x = None
base = pair_five.partition


def recorded(rows, left, right):
    """partition with the node order recorded for the comparison (recomputed from the definition of contacts)."""
    s = base(rows, left, right)
    k = len(rows) - 1
    n = list(rows) + list(left) + list(right)
    color = [0] * (k + 1) + [1] * (1 << k) + [2] * (1 << k)
    masks = [1 << i for i in range(k)] + [0] + list(range(1 << k)) * 2
    groups = [g for g in range(len(n)) if n[g] != 0]

    def adj(g, t):
        g, t = min(g, t), max(g, t)
        if color[g] == color[t]:
            return False
        if g < k:
            return bool(masks[g] & masks[t])
        return g == k or not masks[g] & masks[t]

    s.nodes = [(g, g) for g in groups] + [(g, t) for g in groups for t in groups if adj(g, t)]
    s.audit = rows, left, right
    return s


pair, triple = (1, 1, 8), (1, 1, 1, 7)
T = {
    "one side": (pair, (x, 1, 0, x), (x, 0, x, x)),
    "two supersets": (triple, (x, 0, 1, 0, 1, 0, 0, x), (x, x, 0, x, 0, x, 0, x)),
    "two subsets": (triple, (x, 0, x, 0, x, 0, x, x), (x, 0, 0, 1, 0, 1, 0, x)),
}


def fill(pattern, size, need):
    """Random sizes for the free masks, with all marked rows of degree at least two."""
    k = {4: 2, 8: 3}[len(pattern)]
    while True:
        out = [h for h, v in enumerate(pattern) for _ in range(v or 0)]
        free = [h for h, v in enumerate(pattern) if v is None]
        while len(out) < size:
            out.append(int(rng.choice(free)))
        if all(sum(h >> i & 1 for h in out) >= need for i in range(k)) and out.count(0) >= 2:
            return out


for name, args in T.items():
    k = len(args[0]) - 1
    sets = [(fill(args[1], 10, 2), fill(args[2], 11, 2)) for _ in range(6)]
    check_partition(name, lambda: recorded(*args), k, [a for a, _ in sets], [b for _, b in sets])
    print("  relations of", name, "hold on 6 formal examples")
print("partition relations compared", count)

# ---------------------------------------------------------------- 3. certificates of the three one-step tests
with gzip.open(one_step.FILE) as fh:
    certs = json.load(fh)
for (name, s), cert in zip(one_step.cases(), certs, strict=True):
    if name not in T:
        continue
    mine = base(*T[name])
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
