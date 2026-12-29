"""Reconstruct local certificate hypotheses newly needed beyond degrees 3..5.

Compare each emitted equation, inequality and every matrix coefficient
to an independent symbolic construction, then check the integer factors
by full (both triangles) matrix expansion. Run in search/unequal as
PYTHONPATH=$PWD python3 -B -S <script>.
"""

import gzip
import json
from collections import Counter
from itertools import combinations
from math import gcd


def add(*terms):
    out = Counter()
    for c, row in terms:
        for key, value in row.items():
            out[key] += c * value
    return {k: v for k, v in out.items() if v}


def unit(*key):
    return {key: 1}


ONE = unit("one")


def prob(i):
    return unit("p", i)


def primitive(row, signed):
    if not row:
        return ()
    terms = sorted(row.items())
    den = gcd(*(a for _, a in terms))
    if signed and terms[0][1] < 0:
        den = -den
    return tuple((k, v // den) for k, v in terms)


def verify(s, proof, eq, pos, matrices):
    assert s.one == {0: 1}
    name = {j: (("one",) if j == 0 else k) for k, j in s.ids.items()}
    for key in name.values():
        assert key[0] in ("one", "p", "r", "g", "u", "G")

    def symbolic(row):
        return {name[j]: x for j, x in row.items() if x}

    def check_rows(left, right, sign):
        a, b = ({primitive(r, sign) for r in group} - {()} for group in (left, right))
        assert a == b, (list(a - b)[:1], list(b - a)[:1])

    check_rows(map(symbolic, s.eq), eq, True)
    check_rows(map(symbolic, s.pos), pos, False)
    for stored, expected in zip(s.blocks, matrices, strict=True):
        assert [[symbolic(entry) for entry in line] for line in stored] == expected

    # Expand all columns directly. A factor L gives sum over h of L[:,h]^t M L[:,h].
    residual = Counter()

    def accumulate(row, value):
        assert type(value) is int
        for key, coeff in row.items():
            residual[key] += value * coeff

    for c, row in zip(proof["equalities"], s.eq, strict=True):
        accumulate(symbolic(row), c)
    for c, row in zip(proof["nonnegative"], s.pos, strict=True):
        assert c >= 0
        accumulate(symbolic(row), c)
    for L, M in zip(proof["factors"], matrices, strict=True):
        assert len(L) == len(M)
        assert all(
            len(line) == i + 1 and all(type(x) is int for x in line) for i, line in enumerate(L)
        )
        for h in range(len(M)):
            J = [j for j in range(h, len(M)) if L[j][h]]
            for i in J:
                for j in J:
                    accumulate(M[i][j], L[i][h] * L[j][h])
    # Each trace coordinate is at most 10, all other entries at most 1.
    upper = residual.pop(("one",), 0) + 10 * sum(abs(x) for x in residual.values())
    assert upper < 0, upper
    return upper, sum(len(M) ** 2 for M in matrices)


def grouped(left, right, masks, hypothesis):
    """Mark one or two rows of a ten. All opposite groups are defined by
    their active subset of marks. Sizes in the third context are unused.
    """
    r = len(masks).bit_length() - 1
    assert 1 << r == len(masks)
    sizes = [1] * r + [10 - r] + list(left) + list(right)

    def side(g):
        return 0 if g <= r else 1 + (g > r + len(masks))

    def seen(g):
        return masks[(g - r - 1) % len(masks)]

    groups = [i for i, n in enumerate(sizes) if n != 0]
    colors = [[i for i in groups if side(i) == a] for a in range(3)]

    def live(i, j):
        if side(i) == side(j):
            return False
        i, j = sorted((i, j))
        if i <= r:
            return i == r or bool(seen(j) & (1 << i))
        return not (seen(i) & seen(j))

    def gram(x, y):
        # x=(i,g) denotes R_g f_i. Zero if the two receiving spans are
        # orthogonal or the same singleton has projections on two sides.
        (i, g), (j, t) = x, y
        if g == t:
            if i == j == g:
                return prob(g)
            if i == g or j == t:
                x, y = (i, i), (j, j)
        elif not live(g, t) or (i == j and sizes[i] == 1 and g != i and t != i):
            return {}
        return unit("g", *sorted((x, y)))

    eq, pos = [], [hypothesis]
    nodes = [(i, i) for i in groups] + [(i, j) for i in groups for j in groups if live(i, j)]
    matrices = [[[gram(x, y) for y in nodes] for x in nodes]]
    for C in colors:
        eq.append(add((-1, ONE), *((1, prob(i)) for i in C)))
        fixed = [i for i in C if sizes[i] is not None]
        for i in fixed:
            pos.extend((prob(i), add((sizes[i], ONE), (-9, prob(i)))))
        for k in range(2, len(fixed) + 1):
            for U in combinations(fixed, k):
                n = sum(sizes[i] for i in U)
                D, E = [g for g in colors if g != C]
                pos.append(
                    add(
                        *[(n - 1, prob(i)) for i in U],
                        *(
                            (-8, gram((i, b), (j, c)))
                            for i in U
                            for j in U
                            for b in D
                            for c in E
                            if live(i, b) and live(j, c)
                        ),
                    )
                )
        for x in nodes:
            h = x[1]
            if h in C:
                continue
            Y = [j for j in C if live(h, j)]
            eq.append(add((-1, gram(x, (h, h))), *((1, gram(x, (j, h))) for j in Y)))
            for j in Y:
                eq.append(add((1, gram(x, (j, j))), (-1, gram(x, (j, h)))))
    for i in groups:
        n = sizes[i]
        if n is None or n == 1:
            continue
        targets = [i] + [t for t in groups if live(i, t)]

        def scaled(x, y, i=i, n=n):
            if x == y == i:
                return {("p", i): n}
            if i in (x, y) or x == y:
                return unit("r", i, y if x == i else x)
            return {}

        matrices.append(
            [[add((1, scaled(x, y)), (-1, gram((i, x), (i, y)))) for y in targets] for x in targets]
        )
    return eq, pos, matrices


def marked(masks, hypothesis):
    """One event in the eleven reaches six in a ten. Its three neighbours
    in the other ten see distinct lists in the four misses.
    """
    assert len(masks) == 3
    color = [0] + [1] * 3 + [2] * 4
    vertices = range(8)
    Y, Z = range(1, 4), range(4, 8)
    edges = {(0, i) for i in Y} | {(i, j) for i in Y for j in Z if masks[i - 1] & (1 << (j - 4))}

    def gram(x, y):
        if x is None:
            return ONE if y is None else prob(y[0])
        if y is None:
            return prob(x[0])
        (i, g), (j, t) = sorted((x, y))
        # Reduce <f_i, P_g P_t f_j> as a word. Read the stored free
        # label only after dropping Ids and merging consecutive repeats.
        word = [g] if g == t else [g, t]
        if word and word[0] == color[i]:
            word.pop(0)
        if word and word[-1] == color[j]:
            word.pop()
        if not word:
            if i == j:
                return prob(i)
            return unit("u", i, j) if (i, j) in edges else {}
        if len(word) == 1:
            return {} if (i, j) in edges else unit("G", (i, word[0]), (j, word[0]))
        if i == j:
            return {}
        return unit("G", (i, g), (j, t))

    L = [None] + [(i, t) for i in vertices for t in range(3)]
    matrices = [[[gram(x, y) for y in L] for x in L]]
    eq = []
    pos = [hypothesis] + [add((1, ONE), (-9, prob(i))) for i in vertices]
    for i in range(4):
        eq.append(add((-1, prob(i)), *((1, unit("u", u, v)) for u, v in edges if u == i)))
    eq.append(add((-1, prob(0)), *((1, gram((0, 1), (z, 2))) for z in Z)))
    M = add(*[(1, prob(i)) for i in Y])
    pos.append(add((-2, ONE), (9, M)))
    pos.append(add((-2, ONE), (10, M), *((-8, gram((i, 0), (j, 2))) for i in Y for j in Y)))
    return eq, pos, matrices


def run():
    import mixed_high as mh
    import mixed_high_tens as mt
    import pair_five as pf

    def read(path):
        with gzip.open(path) as f:
            return json.load(f)

    local, tt, pairs = map(read, [mh.FILE, mt.FILE, pf.FILE])
    checks = {}
    for key, system in mt.cases():
        if key == "row-6":
            spec = grouped((4, 6), (None, None), (0, 1), add((1000, prob(0)), (-91, ONE)))
        elif key.startswith("pair-6-6-"):
            m = int(key[-1])
            assert 2 <= m <= 5
            spec = grouped(
                (m - 2, 6 - m, 6 - m, m),
                (None,) * 4,
                (0, 1, 2, 3),
                add((1000, prob(0)), (1000, prob(1)), (-177, ONE)),
            )
        else:
            continue
        checks[key] = verify(system, tt[key], *spec)
    for (name, system), certificate in zip(pf.cases(), pairs, strict=True):
        if name in ((1, 0), (1, 1)):
            a, b = name
            spec = grouped(
                (5, a, b, 5 - a - b),
                (None,) * 4,
                (3, 1, 2, 0),
                add((711, prob(0)), (711, prob(1)), (-109, ONE)),
            )
            checks["five-" + str(name)] = verify(system, certificate, *spec)
    for key, system in mh.cases():
        parts = key.split("-")
        if parts[1:3] != ["4", "3"] or parts[3] not in ("7,11,13", "7,11,15"):
            continue
        hyp = (
            add((18, prob(0)), (-3, ONE), *((6, prob(i)) for i in range(1, 4)))
            if parts[0] == "charge"
            else add((125, prob(0)), (-11, ONE))
        )
        spec = marked(list(map(int, parts[3].split(","))), hyp)
        checks[key] = verify(system, local[key], *spec)
    assert len(checks) == 11
    print(len(checks), "certificate inputs,", sum(x[1] for x in checks.values()), "matrix entries")
    print("Largest upper bound", max(x[0] for x in checks.values()))
    for name, value in checks.items():
        print(name, *value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run()
