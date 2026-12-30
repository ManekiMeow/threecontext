"""Exact labelled controls for the two-neighbor Gram, without a numerical solver.

The cross-context products are signed flows in a formal, indefinite space.
The test checks identities and weights only.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import lcm

import joint_triples_two as cover
from unequal import Bank, View


def fixture(o):
    """Add missing edges in the three directions to a cyclic seed."""
    c, a, b = o
    C = frozenset(range(c))
    A = frozenset(range(c, c + a))
    B = frozenset(range(c + a, c + a + b))
    n = [set() for _ in range(sum(o))]

    def link(i, j):
        n[i].add(j)
        n[j].add(i)

    for y in range(10):
        for k in (0, 1, 2):
            link(y, c + a + (y + k) % 10)
    if c == 11:
        for j in (0, 3, 7):
            link(10, c + a + j)
    if b == 11:
        for j in (0, 3, 7):
            link(j, c + a + 10)
    for i in range(a):
        inds = {i, (i + 4) % 10} if i < 10 else {2, 3, 8}
        if i == 0:
            inds = {0, 1, 5}
        if c == 11 and i in {2, 6}:
            inds.add(10)
        D = set().union(*(n[j] & B for j in inds))
        for j in B - D:
            link(i + c, j)
    for x in A:
        for y in C:
            if not (n[x] & n[y] & B):
                link(x, y)
    for V, U in ((A, C), (C, A)):
        for y in V:
            for j in B - n[y]:
                if not n[y] & n[j] & U:
                    link(y, j)
    for X, Y, Z in permutations((C, A, B)):
        assert len({frozenset(n[i] & Y) for i in X}) == len(X)
        assert all((j in n[i]) == (not (n[j] & n[i] & Z)) for i in X for j in Y)
    return flows((C, A, B), n)


def flows(contexts, n):
    C, A, B = contexts
    o = tuple(map(len, contexts))
    # Construct formal event Grams, with equal totals and different
    # probabilities. An allowed edge may still have inner product zero.
    den = 100
    gram = [[0] * sum(o) for _ in n]
    for side in C, A, B:
        for i, mass in zip(
            sorted(side), [11, 9] + [10] * 8 if len(side) == 10 else [9] * 10 + [10]
        ):
            gram[i][i] = mass
    for U, V in combinations((C, A, B), 2):
        pending = [min(U)]
        parent = {pending[0]: None}
        for i in pending:
            for j in sorted((n[i] & (U | V)) - parent.keys()):
                pending.append(j)
                parent[j] = i
        assert parent.keys() == U | V, (o, U, V, (U | V) - parent.keys())
        remainder = {i: gram[i][i] for i in U | V}

        def put(i, j, t, remainder=remainder):
            gram[i][j] = gram[j][i] = t
            remainder[i] -= t
            remainder[j] -= t

        for i in U:
            for j in n[i] & V:
                if parent[i] != j and parent[j] != i:
                    put(i, j, 1 + (5 * i + 3 * j) % 4)
        for i in reversed(pending[1:]):
            put(i, parent[i], remainder[i])
        assert not any(remainder.values())
    for U in C, A, B:
        assert sum(gram[i][i] for i in U) == den
        for i in range(len(n)):
            assert sum(gram[i][j] for j in U) == gram[i][i] <= den // 9
    return (C, A, B), n, gram, den


def tables(contexts, n, gram, den):
    o = tuple(map(len, contexts))
    c, a, _b = o
    C, A, B = contexts
    mass = [gram[i][i] for i in range(len(n))]
    scale = lcm(*mass)
    step = c * lcm(c - 1, a)
    unit = den * scale**2 * step

    def plain(labels):
        return {i: scale for i in labels}

    def projection(i, labels):
        return {j: (scale // mass[j]) * gram[j][i] for j in labels}

    def entries(cols):
        for j, left in enumerate(cols):
            prods = [sum(t * gram[i][k] for i, t in left.items()) for k in range(len(n))]
            for k, right in enumerate(cols):
                yield j, k, sum(t * prods[i] for i, t in right.items())

    # Test the actual pair machinery, with no global admissibility filters.
    # This one oriented sample is enough since every identity is linear.
    s = Bank((10, 10, 11))
    v = View(s, o)
    s.views = {o: v}
    observations = defaultdict(list)
    for y in C:
        for j in (A | C) - {y}:
            cells = {}
            for side, U in enumerate(contexts):
                for h in (1, 2, 3):
                    cells[side, h] = {
                        i for i in U - {y, j} if int(i in n[y]) + 2 * int(i in n[j]) == h
                    }
            counts = tuple(tuple(len(cells[t, h]) for h in (1, 2, 3)) for t in range(3))
            key = (0, int(j in A)), ((0, 1),) if j in n[y] else (), counts
            observations[key].append((y, j, cells))
    values = {0: unit}
    for key, events in sorted(observations.items()):
        p = v.pairs[key] = v.pair_block(*key)
        samples = c * (a if p.colours[1] else c - 1)
        totals = Counter()
        for y, j, cells in events:
            cols = [plain(C), plain([y]), plain([j])] + [plain(cells[k]) for k in p.cells]
            for (root, side, mask), label in sorted(p.projections.items(), key=lambda t: t[1]):
                assert label == len(cols)
                cols.append(projection((y, j)[root], cells[side, mask]))
            for i, h, ip in entries(cols):
                totals[i, h] += 10 * ip * (step // samples)
        for i, row in enumerate(p.g):
            for h, form in enumerate(row):
                t = totals[i, h]
                if not form:
                    assert t == 0
                    continue
                ((index, coeff),) = form.items()
                assert t % coeff == 0
                assert values.setdefault(index, t // coeff) * coeff == t
    assert len(values) == len(s.ids)

    def evaluate(form):
        return sum(t * values[j] for j, t in form.items())

    return s, values, evaluate, step, unit, plain, projection, entries


def check(o):
    contexts, n, gram, den = fixture(o)
    C, A, B = contexts
    mass = [gram[i][i] for i in range(len(n))]
    s, values, evaluate, step, unit, plain, projection, entries = tables(contexts, n, gram, den)
    # Build the residual from unmatched partners only. No subtraction of
    # aggregate pair quantities, and no use of p.degree or p.counts.
    direct = defaultdict(Counter)
    deficits = defaultdict(Counter)
    used = Counter()
    spare = Counter()
    for y in C:
        NA, NB = n[y] & A, n[y] & B
        d = len(NA), len(NB)
        for union in {len(NB | (n[z] & B)) for z in C - {y} if NA & n[z]}:
            key = d, union
            partners = {z for z in C - {y} if len(NB | (n[z] & B)) == union and NA & n[z]}
            for z in partners:
                centers = {x for x in A if n[x] & C == {y, z}}
                assert len(centers) <= 1
                if centers:
                    used[key] += 1
                    continue
                spare[key] += 1
                D = NB | (B & n[z])
                cols = [
                    plain(C),
                    plain([y]),
                    plain(NA),
                    plain(NB),
                    projection(y, B),
                    plain(D),
                    plain([z]),
                ]
                for i, j, ip in entries(cols):
                    direct[key][i, j] += 10 * step * ip
                parts = [{y}, {z}, C - {y, z}]
                parts.extend([NA, A - NA, NB, D - NB, B - D])
                for i, part in enumerate(parts):
                    deficits[key][i] += (10 * unit // den) * sum(den - 9 * mass[u] for u in part)

    keys = sorted(key for key, count in used.items() if count)
    assert keys == [key for key, block in cover.rows(s, o)]
    old, pos = len(s.blocks), len(s.pos)
    cover.apply(s)
    assert len(values) == len(s.ids)
    assert len(s.blocks) == old + len(keys)
    checks = 0
    for key, block in zip(keys, s.blocks[old:]):
        assert len(block) == 7
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                assert evaluate(form) == direct[key][i, j], (o, key, i, j)
                checks += 1
        for i in range(len(block) + 1):
            assert evaluate(s.pos[pos]) == deficits[key][i] >= 0, (o, key, i)
            checks += 1
            pos += 1
    assert pos == len(s.pos)
    assert sum(spare[key] for key in keys) > 0
    return checks, sum(used.values()), sum(spare[key] for key in keys)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for shape in ((10, 10, 11), (10, 11, 10), (11, 10, 10)):
        checked, matched, extra = check(shape)
        print(shape, checked, "entries and slacks,", matched, "matched,", extra, "spare")
