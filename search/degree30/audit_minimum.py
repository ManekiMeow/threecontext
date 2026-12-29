"""Independent exact control for the minimum-degree averaging identities.

This uses an indefinite Hermitian form with Gaussian-integer entries. The
example exercises the two-root formulas and grouped matrices, including a
degree-six event. It is not a GHZ realization. Run with Python 3.10+ and
assertions enabled. The proof certificate is checked separately.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import lcm, perm

from verify_minimum import DEGREES, problem


def graph():
    """A triangle-free tripartite graph with degrees (6,4), (5,3), (4,3), (3,3)."""
    e = [set() for _ in range(30)]

    def join(v, group):
        for y in group:
            e[v].add(y)
            e[y].add(v)

    for i in range(6):
        join(10+i, [20+(i+j) % 6 for j in (0, 1, 2)])
    for i in range(4):
        join(16+i, [26+j for j in range(4) if j != i])
    join(0, list(range(10, 16)) + list(range(26, 30)))
    for i, k in enumerate([0, 2, 3, 5]):
        join(i+1, [16+i, 26+i, 10+k, 10+(k+1) % 6, 20+(k+4) % 6, 20+(k+5) % 6])
    for i, t in enumerate([20, 23, 24]):
        join(i+16, [t])
        join(i+5, [16+j for j in range(4) if j != i]+[t, 21, 22, 25])
    for i in [0, 1]:
        join(i+8, [26+j for j in range(4) if j != i+2]
             + [10+(i*3+j+1) % 6 for j in range(3)] + [20+i*3])
    return e


CONTEXTS = tuple(tuple(range(i, i+10)) for i in [0, 10, 20])
E = graph()
MASS = [100, 103, 99, 104, 98, 102, 97, 101, 96, 100,
        107, 101, 94, 103, 100, 99, 105, 97, 93, 101,
        107, 107, 108, 109, 108, 108, 88, 89, 87, 89]
assert all(sum(MASS[i] for i in group) == 1000 for group in CONTEXTS)
assert all(not E[i] & E[j] for i in range(30) for j in E[i])
assert all(any(E[u] & E[j] for u in E[i])
           for group in CONTEXTS for i, j in combinations(group, 2))


def trial():
    """Solve integer row and column sums by tree elimination in each pair.

    Entry (i,j) is 1000 times the formal inner product of f_i and f_j.
    The last index, 30, represents the state.
    """
    real = [[0]*31 for _ in range(31)]
    imag = [[0]*31 for _ in range(31)]
    for i in range(30):
        real[i][i] = real[i][30] = real[30][i] = MASS[i]
    real[30][30] = 1000
    for A, B in combinations(CONTEXTS, 2):
        group = set(A+B)
        order = [A[0]]
        parent = {}
        for i in order:
            for j in sorted(E[i] & group):
                if j not in order:
                    order.append(j)
                    parent[j] = i
        assert set(order) == group
        for i, j in product(A, B):
            if j in E[i] and parent.get(j) != i and parent.get(i) != j:
                real[i][j] = real[j][i] = 30+(i*j % 13)
                imag[i][j] = 6-(i+j) % 13
                imag[j][i] = -imag[i][j]
        for j in reversed(order[1:]):
            i = parent[j]
            real[j][i] = real[i][j] = MASS[j]-sum(real[j][v] for v in group if j != v)
            imag[j][i] = -sum(imag[j][v] for v in group)
            imag[i][j] = -imag[j][i]
    for i, group in product(range(30), CONTEXTS):
        assert sum(real[i][j] for j in group) == MASS[i]
        assert sum(imag[i][j] for j in group) == 0
    return real, imag


R, I = trial()
# Multiply vector coefficients by L to keep projections integral. Real parts of
# the resulting inner products are UNIT times the model marks. ONE also clears the sampling denominators.
L = lcm(*MASS)
UNIT = 100*L*L
ONE = UNIT*lcm(*(6*perm(10, a)*perm(10, b)*perm(10, c)
                 for a, b, c in product(range(5), repeat=3) if a+b+c <= 4))


def vector(group, root=None):
    """Sum the listed vectors, or project a root onto their span."""
    if root is None:
        return [(i, L, 0) for i in group]
    return [(i, R[i][root]*(L//MASS[i]), I[i][root]*(L//MASS[i])) for i in group]


def inner(a, b):
    """Real part of a* (R + i I) b in Gaussian-integer coordinates."""
    return sum((x*z+y*w)*R[i][j]+(y*z-x*w)*I[i][j]
               for i, x, y in a for j, z, w in b)


def sample(c):
    """Number of context permutations and ordered draws without replacement."""
    return 6*perm(10, c.count(0))*perm(10, c.count(1))*perm(10, c.count(2))


def moments(s, assign):
    """Average each labelled pattern directly over tuples of distinct events."""
    queries = defaultdict(dict)
    for k, idx in s.ids.items():
        if k[0] == 'moment':
            _, c, e, m = k
            queries[c].setdefault(e, {})[m] = idx
    for c, table in queries.items():
        n = len(c)
        results = Counter()
        pairs = tuple(combinations(range(n), 2))
        for groups in permutations(CONTEXTS):
            for x in product(*(groups[i] for i in c)):
                if len(set(x)) < n:
                    continue
                edges = tuple((i, j) for i, j in pairs if x[j] in E[x[i]])
                for m, idx in table.get(edges, {}).items():
                    results[idx] += UNIT if not m else R[x[m[0]]][x[m[-1]]]*L*L
        for idx in (i for marks in table.values() for i in marks.values()):
            assign(idx, results[idx]*(ONE//(sample(c)*UNIT)))


def cells(groups, i, j):
    """Partition the other events by context and adjacency to i and j."""
    return {(a, mask): tuple(v for v in group if v not in (i, j)
                            and (v in E[i])+2*(v in E[j]) == mask)
            for a, group in enumerate(groups) for mask in [1, 2, 3]}


def averages(s):
    """Build raw two-root, projection and grouped entries from actual event indices."""
    profile_gram, grouped = Counter(), Counter()
    freq, energy, through = Counter(), Counter(), Counter()
    indices = {(d, dest): {p.counts: k+5 for k, p in enumerate(s.rows(dest, d))}
               for d in DEGREES for dest in [0, 1]}
    for groups in permutations(CONTEXTS):
        for dest, i in product([0, 1], groups[0]):
            roots = (0, dest)
            d = tuple(len(E[i].intersection(g)) for g in groups[1:])
            w = ONE//(sample(roots)*UNIT)
            T = [tuple(v for v in g if v in E[i]) for g in groups[1:]]
            lead = [vector((i,))] + [vector(t) for t in T] + [vector(t, i) for t in T]
            appended = defaultdict(list)
            for j in groups[dest]:
                if i == j:
                    continue
                t = cells(groups, i, j)
                n = tuple(tuple(len(t[a, m]) for m in [1, 2, 3]) for a in range(3))
                edges = ((0, 1),) if j in E[i] else ()
                key = roots, edges, n
                p = s.pairs[key]
                freq[key] += w*UNIT
                appended[indices[d, dest][n]].append(j)
                V = [vector((r,)) for r in (30, i, j)] + [vector(t[x]) for x in p.cells]
                V += [None] * len(p.projections)
                for (u, a, m), k in p.projections.items():
                    V[k] = vector(t[a, m], (i, j)[u])
                for a, b in product(range(len(V)), repeat=2):
                    profile_gram[key, a, b] += w*inner(V[a], V[b])
                if j in E[i]:
                    z = vector((j,), i)
                    energy[n] += w*inner(z, z)
                for z in t[1+dest, 3]:
                    k = len(E[z].intersection(groups[dest]))
                    W, U, Z = vector((z,), i), vector((z,), j), vector((z,))
                    sig = (UNIT, L*L*MASS[i], L*L*MASS[z], inner(Z, W),
                           inner(W, W), inner(Z, U), inner(W, U), inner(U, U), L*L*MASS[j])
                    for l, value in enumerate(sig):
                        through[(dest, n), k, l] += w*value
            V = dict(enumerate(lead))
            V.update({k: vector(t) for k, t in appended.items()})
            # Omitted partners have a zero column in the grouped product.
            for a, b in product(V, repeat=2):
                grouped[d, dest, a, b] += inner(V[a], V[b])*(ONE//(60*UNIT))
    return profile_gram, grouped, freq, energy, through, indices


def audit(s):
    """Check all aliases and equations, then compare the aggregated Gram blocks."""
    vals = {}

    def assign(k, v):
        assert k not in vals or vals[k] == v
        vals[k] = v

    def val(row):
        return sum(vals[idx]*v for idx, v in row.items())

    moments(s, assign)
    assert vals[0] == ONE
    profile_gram, grouped, freq, energy, through, indices = averages(s)
    for key, p in s.pairs.items():
        idx, = p.r
        assign(idx, freq[key])
        for a, row in enumerate(p.g):
            for b, term in enumerate(row):
                exact = profile_gram[key, a, b]
                if not term:
                    assert exact == 0
                else:
                    (idx, c), = term.items()
                    assert exact % c == 0
                    assign(idx, exact//c)
    for k, idx in s.ids.items():
        if k[0] == 'energy':
            assign(idx, energy[k[1]])
        elif k[0] == 'through':
            assign(idx, through[k[1:]])
    assert len(vals) == len(s.ids)
    assert all(not val(r) for r in s.eq)
    for (d, dest), block in zip(indices, [b for b in s.blocks if len(b) > 17], strict=True):
        assert len(block) == 5+len(indices[d, dest])
        for i, row in enumerate(block):
            for j, x in enumerate(row):
                assert grouped[d, dest, i, j] == val(x)
    # Also compare the collection of small blocks for individual edges
    # and shared neighbours. Evaluate them in the original event coordinates.
    actual = Counter(tuple(tuple(val(x) for x in row) for row in block)
                     for block in s.blocks if len(block) <= 3)
    expected = Counter()
    for key, p in s.pairs.items():
        if p.edges:
            z = profile_gram[key, 2, 2]
            x = profile_gram[key, 1, 2]
            expected[((z, x), (x, energy[p.counts]))] += 1
    for dest in (0, 1):
        for p in s.rows(dest):
            n, g = p.counts, p.g
            a = 1+dest
            size = n[a][2]
            if not size:
                continue
            t = p.cell(a, 3)
            u, v = (p.projections[j, a, 3] for j in (0, 1))
            forms = [size*p.r, size*g[1][1], g[t][t], g[1][t], g[u][u],
                     g[2][t], g[u][v], g[v][v], size*g[2][2]]
            kmax = 6 if dest == 0 else min(6, 10-n[1][0])
            for k in range(3, kmax+1):
                z, x, e, y, w, h = (through[(dest, n), k, j] for j in range(2, 8))
                expected[((z, x, y), (x, e, w), (y, w, h))] += 1
            for l, f in enumerate(forms):
                truth = {k: through[(dest, n), k, l] for k in range(3, 7)}
                assert sum(truth.values()) == val(f)
                assert all(not truth[k] for k in truth if k > kmax)
                for k in range(3, kmax):
                    assert truth[k] == vals[s.ids['through', (dest, n), k, l]]

    assert actual == expected
    print('Exact values', len(vals), 'nonzero', sum(v != 0 for v in vals.values()),
          'equations', len(s.eq), 'observed profiles', len(freq), 'groups', len(indices),
          'small blocks', actual.total())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so identity assertions are checked')
    audit(problem())
