"""Integer certificates with invisible groups retained. See hidden.md and degree.md.

Only the Python standard library is needed. The generation script
build_hidden.py is optional and its numerical output is never trusted.
"""

from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement
from functools import lru_cache
import json, lzma
from pathlib import Path
from math import ceil


def build(
    k, degree=False, fixed=False, fix_label=False, ordered=False, report_cells=False
):
    """Use total dimension, or keep only words involving a retained group."""
    assert k in (1, 2, 3) or (degree and k == 4)
    mask = (1 << k) - 1
    # (cover, membership, retained). Cover 3 contains the root.
    cells = [(i, m, True) for i in range(3) for m in range(1 << k)]
    # A vertex perpendicular to the root and in exactly one extra row.
    cells += [(i, 1 << a, False) for i in range(4) for a in range(k)]
    # Unretained groups with multiple labels. Cover -1 means unknown.
    # Within one mask these form a projection by a shared label.
    cells.extend((-1, m, False) for m in range(1, mask + 1) if m.bit_count() > 1)
    w = len(cells)
    I = -1
    letters = [I] + list(range(w + 1))
    sym = []
    for perm in permutations(range(3)):
        if ordered and perm != (0, 1, 2):
            continue
        if fixed and perm[0] != 0:
            continue
        for lab in permutations(range(k)):
            if fix_label and lab[0] != 0:
                continue
            sym.append(
                [
                    cells.index(
                        (
                            perm[i] if 0 <= i <= 2 else i,
                            sum(1 << lab[a] for a in range(k) if m >> a & 1),
                            r,
                        )
                    )
                    for i, m, r in cells
                ]
                + [w]
            )

    def meet(x, y):
        """Can the two projection factors have nonzero product?"""
        if I in (x, y) or x == y:
            return True
        if w in (x, y):
            return cells[min(x, y)][2]
        i, m, _ = cells[x]
        j, n, _ = cells[y]
        return (i != j or i == -1) and not (m & n)

    keys = {}

    @lru_cache(None)
    def term(xs):
        t = []
        for x in xs:
            if x != I and (not t or t[-1] != x):
                t.append(x)
        if len(t) > 1 and t[0] == t[-1]:
            t.pop()
        if any(not meet(x, y) for x, y in zip(t, t[1:] + t[:1])):
            return None
        # A nonzero summand would complete a forbidden transversal.
        if len(t) == 3 and all(x < w and cells[x][2] for x in t):
            a, b, c = (cells[x][1] for x in t)
            if a | b | c == mask:
                return None
        return index(tuple(t))

    @lru_cache(None)
    def index(t):
        if not t:
            return keys.setdefault((), len(keys))

        def orbit():
            for perm in sym:
                v = tuple(perm[x] for x in t)
                for i in range(len(t)):
                    z = v[i:] + v[:i]
                    yield z
                    yield z[::-1]

        return keys.setdefault(min(orbit()), len(keys))

    def mon(*xs):
        i = term(xs)
        return C({i: 1}) if i is not None else C()

    def complement(q):
        return ((1, I),) + tuple((-1, x) for x in q)

    def span(q):
        return tuple((1, x) for x in q) + ((-1, w),)

    # Each retained row contains W in its span. The full rows
    # have rank exactly dr, including the hidden intersection.
    covers = [
        [x for x, (i, m, r) in enumerate(cells) if i == j and r] for j in range(3)
    ]
    pieces = [[x for x, (i, m, r) in enumerate(cells) if i == j] for j in range(4)]
    full = [[x for x, (i, m, r) in enumerate(cells) if m >> a & 1] for a in range(k)]
    rows = covers + [[x for x in q if cells[x][2]] for q in full]
    ops = (
        [((1, x),) for x in letters]
        + [complement(q) for q in rows]
        + [span(q) for q in rows]
    )
    ops.extend(complement(q) for q in pieces + full)

    def act(q, a):
        return tuple(sorted((c, a[x] if x >= 0 else x) for c, x in q))

    def entry(q, r, i, j):
        z = C()
        for a, x in q:
            for b, y in r:
                t = term((x, i, y, j))
                if t is not None:
                    z[t] += a * b
        return z

    # Keep one copy of each nontrivial equality or inequality.
    def unique(rows):
        seen = set()
        for v in rows:
            key = tuple(sorted((i, x) for i, x in v.items() if x))
            if key and key not in seen:
                seen.add(key)
                yield dict(key)

    W = mon(w)
    retained = [x for x, (_, _, active) in enumerate(cells) if active]
    anchors = retained + [w]
    if not degree:
        T = mon()
        # Normalized trace of the unused projection of a full extra row.
        gap = C(T)
        for x in full[0]:
            gap.subtract(mon(x))
    lines = []
    for q in rows:
        for i, j in product(letters, repeat=2):
            a = mon(w, i, j)
            for x in q:
                a.subtract(mon(w, x, i, j))
            lines.append(a)
    linear = list(unique(lines))
    ineq = []
    for x, (_, m, r) in enumerate(cells):
        if r and m == mask:
            b = mon(x)
            b.subtract({i: 9 * v for i, v in mon(x, w).items()})
            ineq.append(b)
    # One Gram matrix per orbit of pairs of exterior projections.
    blocks = []
    seen = set()
    for q, r in combinations_with_replacement(ops, 2):
        key = min(tuple(sorted([act(q, a), act(r, a)])) for a in sym)
        if key in seen:
            continue
        seen.add(key)
        middle = letters
        if degree and not any(all(x in anchors for _, x in op) for op in (q, r)):
            middle = anchors
        elif (
            degree and k == 4 and not any(op in (((1, w),), ((1, I),)) for op in (q, r))
        ):
            # A smaller principal submatrix suffices with four labels.
            middle = [I] + anchors
        ls = [i for i in middle if entry(q, r, i, i)]
        if ls:
            blocks.append((len(ls), [entry(q, r, i, j) for i in ls for j in ls]))
    for x in list(keys):
        if len(x) == 4 and (x[0] == x[2] or x[1] == x[3]):
            ineq.append(mon(*x))
    if degree:
        # g is a separate scalar. For a retained resolution R and
        # unused projection J of a full row, tr(R J) <= tr(J).
        N = C()
        for x in retained:
            N.update(mon(x))
        extra = []
        for row in full:
            for a in rows:
                b = C()
                for x in a:
                    b.subtract(mon(x))
                    for y in row:
                        b.update(mon(x, y))
                extra.append(b)
        assert all(any(i in anchors for i in word) for word in keys)
        gap = C({len(keys): 1})
        for b in extra:
            b.update(gap)
            ineq.append(b)
        if fixed or fix_label or report_cells:
            info = [mon(x) for x in retained]
            return blocks, linear, list(unique(ineq)), len(keys) + 1, W, N, gap, info
        return blocks, linear, list(unique(ineq)), len(keys) + 1, W, N, gap
    return blocks, linear, list(unique(ineq)), len(keys), W, T, gap


def check(inputs, certificate):
    B, L, H, n, w = inputs
    y, z, F = certificate
    assert len(y) == len(L) and len(z) == len(H) and len(F) == len(B)
    assert all(0 <= i < n for row in L + H for i in row)
    r = C()

    def add(c, f):
        assert type(c) is int
        for i, v in f.items():
            r[i] += v * c

    for c, f in zip(y, L):
        add(c, f)
    for c, f in zip(z, H):
        assert c >= 0
        add(c, f)
    for (m, A), M in zip(B, F):
        for v in M:
            assert len(v) == m and all(type(x) is int for x in v)
            for i, c in enumerate(v):
                for j, b in enumerate(v):
                    add(c * b, A[i * m + j])
    return r[w], sum(abs(c) for i, c in r.items() if i != w)


def case(k, m, d, a, degree=False):
    # Exclude d*(T+a*gap) <= m. In degree mode use T=N.
    B, L, H, n, w, t, gap = build(k, degree)
    row = C({i: m * v for i, v in w.items()})
    row.subtract({i: d * v for i, v in t.items()})
    row.subtract({i: d * a * v for i, v in gap.items()})
    return B, L, H + [row], n, next(iter(w))


def degree8():
    B, L, H, n, w, N, g, cells = build(1, True, True)
    first = sum(cells[:2], C())
    first.subtract({i: 8 * v for i, v in w.items()})
    row = C({i: 355 * v for i, v in w.items()})
    row.subtract({i: 16 * v for i, v in N.items()})
    row.subtract({i: 64 * v for i, v in g.items()})
    return B, L, H + [row, first], n, next(iter(w))


def degree18():
    for first in (False, True):
        B, L, H, n, w, N, g, cells = build(2, True, first, not first)

        def combination(a, *pairs):
            v = C({i: a * x for i, x in w.items()})
            for col, coeff in zip(pairs[::2], pairs[1::2]):
                v.update({i: coeff * x for i, x in col.items()})
            return v

        def model(limit, *equalities):
            row = combination(36, N, -2, g, -8)
            return B, L + list(equalities), H + [row, limit], n, next(iter(w))

        if not first:
            # First label only in at least five vertices.
            yield "exclusive", model(combination(-5, cells[1], 3))
            continue
        total = sum(cells[:4], C())
        yield "seven", model(combination(-7, total, 1))
        six = combination(0, N, 1, total, -3)
        yield "even", model(combination(-4, cells[0], 1, cells[3], 1), six)


def degree23():
    for ordered in (False, True):
        B, L, H, n, w, N, g, cells = build(1, True, True, ordered=ordered)

        def combination(a, *pairs):
            v = C({i: a * x for i, x in w.items()})
            for col, coeff in zip(pairs[::2], pairs[1::2]):
                v.update({i: coeff * x for i, x in col.items()})
            return v

        def model(eq, *limits):
            row = combination(46, N, -2, g, -8)
            return B, L + eq, H + [row, *limits], n, next(iter(w))

        u, v, p, q, _, z = cells
        if not ordered:
            yield "nine", model([], combination(-9, u, 1, v, 1))
            continue
        sizes = [
            combination(0, N, 7, u, -23, v, -23),
            combination(0, N, 8, p, -23, q, -23),
        ]
        yield "four", model(sizes, combination(-4, v, 1))
        yield "five", model(sizes, combination(-5, z, 1))
        for a, b, c in ((3, 3, 4), (3, 4, 4), (2, 4, 4)):
            counts = (7 - a, a, 8 - b, b, 8 - c, c)
            eq = [
                combination(0, N, count, col, -23) for col, count in zip(cells, counts)
            ]
            yield f"{a}{b}{c}", model(eq)


cases = [(1, 63, 5, 0), (2, 83, 8, 3), (3, 15, 2, 3)]

degrees = [(1, 43, 2, 4), (2, 35, 2, 4), (3, 29, 2, 8), (4, 22, 2, 32)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for k, m, d, a in cases + degrees:
        degree = (k, m, d, a) in degrees
        inputs = case(k, m, d, a, degree)
        name = "degree" if degree else "hidden"
        with lzma.open(Path(__file__).with_name(f"{name}{k}.xz"), "rt") as f:
            certificate = json.load(f)
        base, err = check(inputs, certificate)
        limit = ceil(m / d) + int(degree and k == 4)
        assert base + limit * err < 0
        if degree:
            # Raising t by 1/e in the final row changes only the
            # root coefficient. For k=4 the moment bound is raised from 11 to 12.
            e = {1: 2, 2: 8, 3: 8, 4: 4}[k]
            assert m * e + 1 <= limit * d * e
            assert e * (base + limit * err) + certificate[1][-1] < 0
        print(
            f"{name} k={k}: {len(inputs[0])} Gram matrices, {inputs[3]} moments, upper bound {base+limit*err}"
        )
    with lzma.open(Path(__file__).with_name("degree8.xz"), "rt") as f:
        base, err = check(degree8(), json.load(f))
    assert base + 23 * err < 0
    print("degree k=1, eight in first cover", base + 23 * err)
    for test, inputs in degree18():
        with lzma.open(Path(__file__).with_name(f"degree18_{test}.xz"), "rt") as f:
            certificate = json.load(f)
        base, err = check(inputs, certificate)
        # Raise 36 to 36 + 1/9 in the penultimate inequality.
        bound = 9 * (base + 19 * err) + certificate[1][-2]
        assert bound < 0
        print("degree k=2, n=18", test, bound)
    for test, inputs in degree23():
        with lzma.open(Path(__file__).with_name(f"degree23_{test}.xz"), "rt") as f:
            certificate = json.load(f)
        base, err = check(inputs, certificate)
        # Raise 46 to 46 + 1/12 in the count inequality.
        coeff = certificate[1][-1 if test.isdigit() else -2]
        bound = 12 * (base + 24 * err) + coeff
        print("degree k=1, n=23", test, bound)
        assert bound < 0
