"""Restrictions on two nearly uniform tens, independent of the third size."""

from collections import Counter
import gzip
from itertools import product, permutations
import json
from pathlib import Path
import sys

from four_cycle import verify
from local import verdict
from unequal import Bank, Form, total

D = 50000
FILE = Path(__file__).with_suffix(".json.gz")


def interval(s, mass, count):
    s.pos.extend([(D + 1) * count * s.one - D * mass, D * mass - (D - 1) * count * s.one])


def projection(data, contact):
    """Unscaled Gram of sums of weighted vectors and their projections.
    Only groups of the two tens appear. No variable uses the size of C.
    """
    s = Bank((10, 10, 11))
    groups = range(len(data))
    by = [[i for i in groups if data[i][0] == side] for side in (0, 1)]
    nodes = [(i, c) for i in groups for c in range(3)]
    p = [s.var("p", i) for i in groups]
    z = Form()

    def bare(i, j):
        if i == j:
            return p[i]
        if contact(i, j) is False:
            return z
        return s.var("b", *sorted((i, j)))

    def gram(x, y):
        i, c = x
        j, d = y
        h, g = data[i]
        t, _ = data[j]
        if i == j and c != d and h not in [c, d] and g == 1:
            return z
        if c == d:
            if h == c or t == d:
                return bare(i, j)
            if contact(i, j) is True:
                return z
        elif h == c and d == t:
            return bare(i, j)
        elif h == c:
            return gram((i, d), (j, d))
        elif t == d:
            return gram((i, c), (j, c))
        return s.var("g", *sorted((x, y)))

    s.blocks = [
        [[s.one] + [p[i] for i, c in nodes]]
        + [[p[i]] + [gram(x, (i, c)) for x in nodes] for i, c in nodes]
    ]
    for i, (side, n) in enumerate(data):
        interval(s, 10 * p[i], n)
        t = gram((i, 1 - side), (i, 2))
        s.pos.extend(
            [(n - 1) * p[i] - 8 * t, (9 - n) * (s.one - p[i]) - 8 * (s.one - 2 * p[i] + t)]
        )
    for side, J in enumerate(by):
        if sum(data[i][1] for i in J) == 10:
            for x in nodes:
                s.eq.append(total(gram(x, (i, side)) for i in J) - p[x[0]])
    return s, p, bare


def marks(c, center=False):
    """c includes the empty mask. Optional full-mask event sees only the marks."""
    k = len(c).bit_length() - 1
    assert len(c) == 1 << k and min(c) >= 0 and sum(c) == 10
    masks = [m for m, n in enumerate(c) if n]
    data = [(0, 1)] * k + [(1, c[m]) for m in masks]

    def contact(i, j):
        i, j = sorted((i, j))
        return i < k <= j and bool(masks[j - k] >> i & 1)

    s, p, bare = projection(data, contact)
    for i in range(k):
        s.eq.append(p[i] - total(bare(i, j) for j in range(k, len(p))))
    if center:
        assert c[-1] == 1
        s.eq.append(p[-1] - total(bare(i, len(p) - 1) for i in range(k)))
    s.dedup()
    return s


def square(d, e):
    # Two degree-three marks in the first ten and two marks of
    # degrees d,e in the second ten. Each pair has codegree two.
    data = [
        (0, 1),
        (0, 1),
        (1, 1),
        (1, 1),
        (0, d - 2),
        (0, e - 2),
        (1, 1),
        (1, 1),
        (0, 12 - d - e),
        (1, 6),
    ]

    def contact(i, j):
        if data[i][0] == data[j][0]:
            return False
        i, j = sorted((i, j))
        if i < 4 and j < 4:
            return True
        if i < 4:
            return j == (6, 7, 4, 5)[i]
        return None

    s, _, _ = projection(data, contact)
    s.dedup()
    return s


def cells(c):
    k = len(c).bit_length() - 1
    s = Bank((10, 10, 11))
    r = s.one
    z = Form()
    A = [(0, 1 << i) for i in range(k)]
    B = [(1, m) for m, d in enumerate(c) if d]
    L = A + B

    def p(i):
        return s.var("p", i)

    for i in L:
        t = 1 if i[0] == 0 else c[i[1]]
        s.pos.extend([(D + 1) * t * r - D * p(i), D * p(i) - (D - 1) * t * r])
    s.eq.append(total(p(i) for i in B) - 10 * r)

    def K(i, j):
        if i == j:
            return p(i)
        if i[0] == j[0] or not (i[1] & j[1]):
            return z
        return s.var("k", *sorted((i, j)))

    X = [[K(i, j) for i in L] for j in L]
    for i in A:
        s.eq.append(p(i) - total(K(i, j) for j in B))
    for mask in range(1 << k):
        loc = [i for i, (side, m) in enumerate(L) if bool(m & mask) == (side == 0)]
        if not any(L[i][0] for i in loc):
            continue

        def variable(i, j, mask=mask):
            return s.var("w", mask, min(i, j), max(i, j))

        s.blocks.append([[variable(i, j) for i in loc] for j in loc])
        for i, j in product(loc, repeat=2):
            X[i][j] = X[i][j] - variable(i, j)
    s.blocks.append(X)
    for i in range(len(L)):
        s.eq.append(total(X[i][k:]))
    s.dedup()
    return s


def four(z, w, i, j, l):
    c = [0] * 16
    for bit, x, y, h, n in [(1, z[0], w[0], i, 4), (2, z[1], w[1], j, 4), (0, 1, 1, l, 2)]:
        c[bit + 12] = h
        c[bit + 4] = x - h
        c[bit + 8] = y - h
        c[bit] = n - x - y + h
    if min(c) < 0:
        raise ValueError(c)
    return tuple(c)


def tests():
    yield "three common", cells((5, 1, 1, 3))
    for d, e in [(3, 3), (3, 4), (4, 4)]:
        yield "two threes", square(d, e)
    for masks in [(3, 5), (3, 5, 6)]:
        for d in product((3, 4), repeat=3):
            if d[1] > d[2]:
                continue
            c = [0] * 8
            c[7] = 1
            for m in masks:
                c[m] = 1
            for j in range(3):
                c[1 << j] = d[j] - 1 - sum(m >> j & 1 for m in masks)
            c[0] = 10 - sum(c)
            if min(c) >= 0:
                yield "two squares", marks(c, True)
    for a, m, n in [(3, 0, 1), (3, 0, 2), (3, 1, 2), (4, 0, 2), (4, 1, 1), (4, 2, 2)]:
        c = (2 - a + m + n, 4 - m, 4 - n, 0, a - m - n, m, n, 0)
        yield "third", marks(c)
    U, V, M = (2, 1), (1, 2), (1, 1)
    for t in [(0, 0, 0), (0, 0, 1), (1, 1, 0)]:
        yield "same", marks(four(U, U, *t))
    yield "same", cells(four(U, U, 0, 1, 0))
    for t in [(0, 0, 0), (1, 0, 1), (1, 1, 0), (0, 1, 1)]:
        yield "opposite", marks(four(U, V, *t))
    for t in [(0, 1, 1), (1, 1, 0)]:
        yield "mixed", marks(four(M, U, *t))


I = range(4)
P = list(permutations(I))


def block(a):
    s = {(i, i) for i in I}
    if a == 1:
        s.add((0, 1))
    if a == 2:
        s.update({(0, 1), (1, 2)})
    if a == 3:
        s.update({(0, 1), (1, 2), (2, 0)})
    return s


def high(S, h):
    return {i for i in I if sum(p[h] == i for p in S) == 2}


def perm(G, p, q):
    return {(p[i], q[j]) for i, j in G}


def cases():
    for a in range(4):
        F = block(a)
        A, B = [high(F, i) for i in range(2)]
        aut = [(p, q) for p, q in product(P, repeat=2) if perm(F, p, q) == F]
        for b in range(a + 1):
            cand = {tuple(sorted(perm(block(b), p, q))) for p, q in product(P, repeat=2)}
            for L in sorted(cand):
                G = set(L)
                if F & G:
                    continue
                C, D = [high(G, i) for i in range(2)]
                if not (set(product(A, D)) | set(product(C, B))) <= F | G:
                    continue
                if any(tuple(sorted(perm(G, p, q))) < L for p, q in aut):
                    continue
                yield a, b, F, G


def mat(F, G):
    return (
        [frozenset(range(2, 6)), frozenset(range(6, 10))]
        + [frozenset([0, 6 + i] + [2 + j for j in I if (i, j) in F]) for i in I]
        + [frozenset([1, 2 + j] + [6 + i for i in I if (i, j) in G]) for j in I]
    )


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import solve, round_dual

        sys.path.insert(0, str(FILE.parent.parent))
        from reflected_31 import propose

        local, duals = [], []
    else:
        local, duals = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    for i, (label, s) in enumerate(tests()):
        if create:
            ans = solve(
                s, options={"direct_solve_method": "faer", "static_regularization_constant": 1e-6}
            )
            local.append(round_dual(s, ans))
        if not verdict(s, local[i]):
            raise ValueError("bad local certificate", i)
        counts[label] += 1
    assert len(local) == sum(counts.values()) == 32
    print(dict(counts))
    counts = Counter()
    for i, (a, b, F, G) in enumerate(cases()):
        rows = mat(F, G)
        if create:
            duals.append(propose(rows))
        verify(rows, duals[i])
        counts[a, b] += 1
    assert len(duals) == sum(counts.values()) == 49
    print(dict(counts))
    if create:
        FILE.write_bytes(
            gzip.compress(json.dumps([local, duals], separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
