"""Reconstruct matched and spare pair blocks on exact labelled formal data."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import lcm
from types import SimpleNamespace

from unequal import Form  # isort: skip
from projections import Pair, Projected

import joint_two_cells as cells
from control_triples_two import fixture


def check(shape):
    contexts, n, gram, den = fixture(shape)
    mass = [gram[i][i] for i in range(len(n))]
    scale = lcm(*mass) ** 2
    step = lcm(90, 100, 110)
    # Each context-size order averages two physical orders.
    unit = den * scale**2 * step

    def plain(labels):
        return {i: scale for i in labels}

    def projection(vec, labels):
        out = {}
        for j in labels:
            out[j], rem = divmod(sum(t * gram[i][j] for i, t in vec.items()), mass[j])
            assert rem == 0
        return out

    def ip(left, right):
        return sum(t * s * gram[i][j] for i, t in left.items() for j, s in right.items())

    def form(x):
        return Form({0: x}) if x else Form()

    def value(f):
        return f.get(0, 0)

    def products(cols):
        for j, left in enumerate(cols):
            for k, right in enumerate(cols):
                yield j, k, ip(left, right)

    s = SimpleNamespace(views={}, incidence_parts={}, blocks=[], pos=[])
    samples = Counter()
    direct = defaultdict(Counter)
    deficits = defaultdict(Counter)
    counts = defaultdict(Counter)
    for A, B, C in permutations(contexts):
        o = a, b, _c = tuple(map(len, (A, B, C)))
        v = s.views.setdefault(o, Projected())
        v.context_sizes = o
        for x in A:
            yset, zset = n[x] & B, n[x] & C
            d = len(yset), len(zset)
            if d[0] == 2:
                if (o, d) not in s.incidence_parts:

                    def empty():
                        return [[Form() for _ in range(6)] for _ in range(6)]

                    s.incidence_parts[o, d] = empty(), empty(), None
                T, P, _ = s.incidence_parts[o, d]
                root = plain([x])
                H = plain(yset)
                X = [
                    root,
                    H,
                    plain(zset),
                    projection(root, B),
                    projection(root, C),
                    projection(H, C),
                ]
                for block, cols in ((T, X), (P, [projection(w, A) for w in X])):
                    for j, k, u in products(cols):
                        block[j][k].add(form(u), 100 * (step // a))
            for y in (A | B) - {x}:
                dest = int(y in B)
                # Retain exactly those marks used by the new rows.
                if dest and not (d[1] == 2 and len(n[x] & n[y] & C) == 2):
                    continue
                groups = {
                    (k, h): {j for j in W - {x, y} if int(j in n[x]) + 2 * int(j in n[y]) == h}
                    for k, W in enumerate((A, B, C))
                    for h in (1, 2, 3)
                }
                labels = [r for r, g in groups.items() if g]
                sizes = tuple(tuple(len(groups[k, h]) for h in (1, 2, 3)) for k in range(3))
                key = dest, y in n[x], sizes
                cols = [plain(A), plain([x]), plain([y])] + [plain(groups[r]) for r in labels]
                proj = {}
                for i, z in enumerate((x, y)):
                    for k, h in labels:
                        if k not in (0, dest) and h & (1 << i):
                            proj[i, k, h] = len(cols)
                            cols.append(projection(plain([z]), groups[k, h]))
                if key not in v.pairs:
                    G = [[Form() for _ in cols] for _ in cols]
                    v.pairs[key] = Pair(
                        sizes, (0, dest), ((0, 1),) if y in n[x] else (), Form(), G, labels, proj
                    )
                p = v.pairs[key]
                factor, rem = divmod(step, a * (b if dest else a - 1))
                assert rem == 0
                p.r.add(form(unit // step), factor)
                for j, k, u in products(cols):
                    p.g[j][k].add(form(u), 10 * factor)

        # Direct unordered pair sum in B, no use of incidence or marked coordinates.
        for y, z in combinations(B, 2):
            U = A & (n[y] | n[z])
            I = A & n[y] & n[z]
            D = C & (n[y] | n[z])
            W = C & n[y] & n[z]
            if not I:
                continue
            roots = {x for x in A if (B & n[x]) == {y, z}}
            assert len(roots) <= 1
            key = o, len(D), bool(roots)
            samples[key] += 1
            H = plain([y, z])
            cols = [
                plain(A),
                H,
                projection(H, A),
                projection(H, C),
                plain(U),
                plain(I),
                plain(D),
                plain(W),
            ]
            if roots:
                X = plain(roots)
                cols += [X, projection(X, B), projection(X, C)]
            for j, k, u in products(cols):
                direct[key][j, k] += 100 * step * u
            for j, L in enumerate((U, I, W)):
                counts[key][j] += 100 * unit * len(L)
            for j, L in enumerate(({y, z}, B - {y, z}, I, U - I, A - U, W, D - W, C - D)):
                deficits[key][j] += (100 * unit // den) * sum(den - 9 * mass[i] for i in L)
            for j, L in enumerate(({y, z}, B - {y, z}), 8):
                V = plain(L)
                r = Counter()
                for proj, t in ((projection(V, A), 2), (projection(V, C), 2), (V, -1)):
                    for i, k in proj.items():
                        r[i] += t * k
                deficits[key][j] += 100 * step * (len(L) * ip(V, V) - ip(r, r))

    # All quantities above sum over equal-size permutations. Omitting the
    # common divisor throughout scales both sides by two.
    cells.apply(s)
    groups = sorted((o, h) for o, h, taken in samples if taken)
    assert len(s.blocks) == 2 * len(groups) and len(s.pos) == 20 * len(groups)
    seen = Counter()
    checks = 0
    for pos, (o, h) in enumerate(groups):
        _, j = cells.matched(s, o, h)
        _, k = cells.all_pairs(s, o, h)
        for tag in (0, 1):
            key = o, h, not tag
            seen[not tag] += samples[key]
            block = s.blocks[2 * pos + tag]
            for i, row in enumerate(block):
                for v, f in enumerate(row):
                    assert value(f) == direct[key][i, v], (key, i, v, value(f), direct[key][i, v])
                    checks += 1
            for i, f in enumerate(j):
                assert value(f if not tag else k[i] - f) == counts[key][i]
                checks += 1
            for i in range(10):
                assert value(s.pos[20 * pos + 10 * tag + i]) == deficits[key][i], (key, i)
                checks += 1
    print(
        shape,
        len(groups),
        "groups,",
        seen[True],
        "matched,",
        seen[False],
        "spare,",
        checks,
        "entries",
    )
    assert seen[True] and seen[False]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for shape in [(10, 10, 11), (10, 11, 10), (11, 10, 10)]:
        check(shape)
