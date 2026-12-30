"""Additional integer moment tests for some index-six candidates.

Orbit matrices are stored as lists of first rows of circulant blocks.
A short recurrence reconstructs the integer vectors used for the tests.
"""

from collections import Counter, defaultdict

from multiplier_catalog import graph
from multiplier_cycles import Pattern, system


def augmented(g):
    blocks, relations = system(g)
    eq = set(relations)
    ine = set()
    Fourier = []
    large = {}

    def add(indices, rhs, factor=1, le=False):
        t = Counter(indices)
        t[rhs] -= factor
        row = tuple(sorted((k, v) for k, v in t.items() if k and v))
        if row:
            (ine if le else eq).add(row)

    def pair(x, y):
        return g.index((x, y)) if len(g.S[x[0], y[0]]) > g.h else 1

    group = [a for s, a in g.actions if s == tuple(g.parts)]
    gen = next(t for t in group if len({pow(t, i, g.p) for i in range(g.h)}) == g.h)
    powers = [pow(gen, i, g.p) for i in range(g.h)]

    def prep(mid):
        out = []
        seen = set()
        for k, r in sorted(mid):
            if (k, r) in seen:
                continue
            chunk = [(k, t * r % g.p) for t in powers]
            out.extend(chunk)
            seen.update(chunk)
        assert sorted(mid) == sorted(out)
        return out

    # Identify the blocks with full multiplier stabilizer.
    ix = 0
    for x, z in g.endpoints():
        mid = [
            y for k in g.parts if k not in (x[0], z[0]) for y in g.neighbours(x, k) if g.edge(y, z)
        ]
        if not mid:
            continue
        if z[1] == 0:
            rest = prep(mid)
            ixes = [mid.index(y) for y in rest]
            M = blocks[ix]
            Fourier.append(([[M[t][j] for j in ixes] for t in ixes[:: g.h]], None))
            large[ix] = ixes
        ix += 1
    assert ix == len(blocks)
    blocks = [(B, None) for ix, B in enumerate(blocks) if ix not in large]
    # Same basis, distinct endpoints
    seen = set()
    for i in g.parts:
        for delta in range(1, g.p):
            if (i, delta) in seen:
                continue
            for s, t in g.actions:
                seen.update([(s[i], t * delta % g.p), (s[i], -t * delta % g.p)])
            x = (i, 0)
            z = (i, delta)
            middle = [y for j in g.parts if j != i for y in g.neighbours(x, j) if g.edge(y, z)]
            if not middle:
                continue
            mat = [[g.index((x, y, z, w)) for w in middle] for y in middle]
            for row in mat:
                for part in g.parts:
                    if part != i:
                        add([v for w, v in zip(middle, row) if w[0] == part], 0)
            blocks.append((mat, None))
    seen = set()
    for i in g.parts:
        if i in seen:
            continue
        seen.update(s[i] for s, _ in g.actions)
        x = (i, 0)
        mid = prep([y for j in g.parts if j != i for y in g.neighbours(x, j)])
        first = mid[:: g.h]
        T = [[pair(x, b) if b == c else g.index((x, b, c)) for c in mid] for b in first]
        # Gram of P_x P_b P_x. Its difference from the preceding
        # triple Gram is the Gram of (I-P_x) P_b P_x.
        V = [[g.index((x, b, x, c)) for c in mid] for b in first]
        for b, row in zip(first, V):
            for part in g.parts:
                if part != i:
                    add([v for c, v in zip(mid, row) if c[0] == part], pair(x, b))
            for v in row:
                add([], v, 1, True)
                add([v] * 9, pair(x, b), 1, True)
            add([g.index((x, b, z, b)) for z in g.neighbours(b, i)], pair(x, b))
        Fourier.append((V, None))
        Fourier.append((T, V))
    return blocks, Fourier, sorted(eq), sorted(ine)


def expand(h, code):
    r, *seeds = code
    assert len(seeds) % 2 == 0
    row = []
    for a, b in zip(seeds[::2], seeds[1::2]):
        u = [a, b]
        for j in range(2, h):
            u.append(r * u[-1] // 10**18 - u[-2])
        row += u
    return row


def correlations(vectors, h, n):
    """Sum integer circular correlations using Kronecker substitution.

    Products of polynomials in a large base give ordinary convolution.
    The base is greater than twice the worst possible coefficient, so
    balanced digits recover signed coefficients exactly. Fold mod X^h-1.
    """
    assert all(len(v) == n * h for v in vectors)
    max_entry = max(abs(x) for v in vectors for x in v)
    bits = (2 * h * len(vectors) * max_entry**2).bit_length() + 1
    base = 1 << bits
    sums = [[0] * n for _ in range(n)]

    def pack(seq):
        x = 0
        for s in reversed(seq):
            x = (x << bits) + s
        return x

    for v in vectors:
        parts = [v[k : k + h] for k in range(0, n * h, h)]
        positive = [pack(u) for u in parts]
        negative = [pack([u[0]] + u[:0:-1]) for u in parts]
        for i in range(n):
            for j in range(n):
                sums[i][j] += negative[i] * positive[j]
    for i in range(n):
        for j in range(n):
            value = sums[i][j]
            row = [0] * h
            for k in range(2 * h - 1):
                value, t = divmod(value + base // 2, base)
                row[k % h] += t - base // 2
            assert value == 0
            yield i, j, row


def verify(name, eq_weights, ine_weights, tests):
    g = Pattern(graph(name))
    plain, circular, eq, ine = augmented(g)
    coeff = Counter()
    assert min(ine_weights) >= 0
    for weights, relations in ((eq_weights, eq), (ine_weights, ine)):
        assert len(weights) == len(relations)
        for t, row in zip(weights, relations):
            for j, c in row:
                coeff[j] -= t * c
    vectors = defaultdict(list)
    for k, *v in tests:
        assert 0 <= k < len(plain) + len(circular)
        if k >= len(plain):
            vectors[k - len(plain)].append(expand(g.h, v))
            continue
        M = plain[k][0]
        assert len(v) == len(M)
        for a, row in zip(v, M):
            for b, key in zip(v, row):
                coeff[key] += a * b
    for k, rows in vectors.items():
        M, N = circular[k]
        for i, j, corr in correlations(rows, g.h, len(M)):
            for offset, c in enumerate(corr, j * g.h):
                coeff[M[i][offset]] += c
                if N is not None:
                    coeff[N[i][offset]] -= c
    err = sum(abs(c) for i, c in coeff.items() if i > 1)
    print(f"{name} constant {coeff[1]}, error {err}", flush=True)
    assert coeff[1] + err < 0
