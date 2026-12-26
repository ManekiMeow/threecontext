"""Direct checks of the reverse-degree model using Gaussian integers.

Each case uses a synthetic triangle-free graph with Hermitian row sums.
The examples are indefinite, so these checks apply to identities and Gram
entries only. They are separate from the exclusion certificate.
"""

import audit_minimum as trial
from audit_minimum import CONTEXTS, vector
from collections import Counter
from math import lcm
from itertools import product
from verify_reverse_limit import ReverseFive, cases, H, J, D, B, K

A, BCX, C = CONTEXTS
x = 20
b = 10


def graph(n, h, pq):
    """A synthetic support with the prescribed partition of the nine rows."""
    e = [set() for _ in range(30)]

    def join(u, v):
        e[u].add(v)
        e[v].add(u)

    join(20, 10)
    for i in range(h):
        join(20, i)
    for i in range(1, 10):
        for z in [i, i % 9 + 1]:
            join(i + 20, z + 10)
        if i <= n:
            join(i + 20, 10)
            for y in [i - 1, i, i + 4]:
                join(i + 20, y % h)
        else:
            for y in [(i + 1) % h, (i + 2) % h]:
                join(i + 20, y)
            if pq:
                p, q = pq
                if i <= n + p or i > n + p + q:
                    join(i + 20, 8)
                if i > n + p:
                    join(i + 20, 9)
            else:
                join(i + 20, h + (i - n - 1) % (10 - h))
                join(i + 20, h + (i - n) % (10 - h))
    for i in range(h):
        if e[i] == {20}:
            join(i, 29)
    for i in range(h, 10):
        join(i, 10)
    for i in A:
        for j in BCX[1:]:
            if not (e[i] & e[j]):
                join(i, j)
    assert all(not e[i] & e[j] for i in range(30) for j in e[i])
    return e


def check(pq, n=4, h=None, marked=None):
    """Evaluate every equality and compare each block with its direct vectors."""
    if h is None:
        h = 8 if pq else 7
    trial.E = E = graph(n, h, pq)
    trial.MASS[20:] = [21, 109, 108, 109, 109, 108, 109, 109, 109, 109]
    assert sum(trial.MASS[20:]) == 1000
    trial.L = L = lcm(*trial.MASS)
    trial.R, trial.I = trial.trial()
    trial.L = L = L**2
    one = 1000 * L**2
    groups = [C[1 : n + 1], C[n + 1 :]]
    if pq:
        p, q = pq
        r = groups.pop()
        groups.extend(g for g in (r[:p], r[p : p + q], r[p + q :]) if g)
    if marked is not None:
        i, j = marked
        a1, a2 = groups
        groups = [v for v in (a1[:i], a1[i:], a2[:j], a2[j:]) if v]
    K0 = len(groups)
    off = K0 + 2

    def profile(y, z):
        return tuple(
            0 if pq and a == J else int(bool(E[y] & E[z] & set(S)))
            for a, S in enumerate(sides[:3])
        )

    sides = [A[:h], A[h:], BCX[1:], (10,)]
    s = ReverseFive(pq, n=n, h=h, marked=marked)
    vals = Counter({0: one})

    def add(key, v):
        if key in s.ids:
            vals[s.ids[key]] += v

    def val(row):
        return sum(vals[i] * v for i, v in row.items())

    def vec(i):
        return vector([i])

    def ip(v, w):
        return 9 * trial.inner(v, w)

    def mass(v):
        return ip(v, v)

    def project(zs, group):
        return sum((vector(zs, r) for r in group), [])

    def gram(cols):
        return [[ip(u, v) for v in cols] for u in cols]

    direct = []
    for T, S in enumerate(sides):
        for d in s.table[T]:
            ids = (
                [a for a in range(K0) if d[a]]
                + ([K0] if T in (H, B) else [])
                + ([K0 + 1] if T == J else [])
            )
            vs = [z for z in S if tuple(len(E[z].intersection(g)) for g in groups) == d]
            roots = groups + [(x,), (b,)]
            direct.append(gram([project(vs, roots[i]) for i in ids]))
        for z in S:
            d = tuple(len(E[z].intersection(g)) for g in groups)
            assert d in s.table[T], (n, h, T, z, d)

            def key(*k):
                return ('m', T, d, *k)

            add(key('count'), one)
            p = [project([z], g) for g in groups + [(x,), (b,)]]
            for i, g in enumerate(groups):
                add(key('energy', i), sum(mass(vector([z], v)) for v in g))
            for i, j in product(range(off), repeat=2):
                add(key(i, j), ip(p[i], p[j]))
    for (i, j), data in s.rows.items():
        for row in data:
            flags = row['flags']
            cells = row['cells']
            gdim = len(s.blocks[len(direct)])
            mat = [[0] * gdim for _ in range(gdim)]
            direct.append(mat)
            drop = next(c[K] for (t, m), c in cells.items() if t == J)

            def var(k, v):
                add(('p', i, j, flags, *k), v)

            for y, z in product(groups[i], groups[j]):
                if y == z:
                    continue
                if profile(y, z) != flags:
                    continue
                var(('r',), one)
                for k, v in zip(['tx', 'ty', 'tz'], (x, y, z)):
                    var((k,), mass(vec(v)))
                cols = [vec(30), vec(x), vec(y), vec(z)]
                for (T, m), p in cells.items():
                    vs = [a for a in sides[T] if int(y in E[a]) + 2 * int(z in E[a]) == m]
                    var(('n', T, m), len(vs) * one)
                    for a in p:
                        assert len(cols) == p[a]
                        cols.append(vector(vs, [None, x, y, z, b][a]))
                    for a, c in product(p, repeat=2):
                        var(('g', T, m, a, c), ip(cols[p[a]], cols[p[c]]))
                for a, c in product(range(len(cols)), repeat=2):
                    q = ip(cols[a], cols[c])
                    var(('w', a, c), q)
                    if drop not in (a, c):
                        mat[a - int(a > drop)][c - int(c > drop)] += q
    fixed = [
        vec(30),
        vec(x),
        vec(b),
        vector(sides[H]),
        vector(sides[H], x),
        vector(sides[J], b),
        vector([b], x),
    ]

    def single_row(y):
        a = []
        for S in sides:
            a.append(E[y].intersection(S))
        return [
            vec(y),
            vector(a[H]),
            vector(a[H], y),
            vector(a[H], x),
            vector(a[J]),
            vector(a[J], y),
            vector(a[J], b),
            vector(a[D]),
            vector(a[D], y),
            vector(a[B], y),
        ]

    init = list(fixed)
    for u, g in enumerate(groups):
        ids = [
            a
            for a in range(9)
            if (u >= s.first_r or a not in (4, 5, 6)) and (u != K0 - 1 or a not in (0, 2, 5, 8))
        ]
        fixed.extend(sum((single_row(k)[i] for k in g), []) for i in ids)
    direct.append([[t * s.P for t in rw] for rw in gram(fixed)])

    def compose(z, v):
        # project v onto z
        a = sum(trial.R[z][j] * p - trial.I[z][j] * q for j, p, q in v)
        b = sum(trial.I[z][j] * p + trial.R[z][j] * q for j, p, q in v)
        m = trial.MASS[z]
        assert a % m == b % m == 0
        return [(z, a // m, b // m)]

    allgroups = groups + [(x,)]
    for T, S in enumerate(sides):
        opp = BCX if T in (H, J) else A
        for d in s.cols[T]:
            vs = [z for z in S if tuple(len(E[z].intersection(g)) for g in groups) == d]
            r = d + (int(T in (H, B)),)
            hits = [i for i in range(K0 + 1) if r[i]]
            mis = [i for i in range(K0 + 1) if r[i] < len(allgroups[i])]
            roots = allgroups + [(b,)]
            ids = hits + ([K0 + 1] if T == J else []) + [i + off for i in mis]

            def projected(i, z):
                return (
                    project([z], roots[i]) if i < off else compose(z, project(opp, roots[i - off]))
                )

            cs = [sum((projected(i, z) for z in vs), []) for i in ids[:-1]]
            direct.append(gram(cs))
            mat = [[0] * (len(hits) + len(mis) + 1) for _ in range(len(hits) + len(mis) + 1)]
            for z in vs:

                def col(*key):
                    return ('col', T, d, *key)

                hits1 = [E[z].intersection(g) for g in allgroups]
                mis1 = [set(g) - E[z] for g in allgroups]
                for i in hits:
                    add(col('hit', i), mass(vector(hits1[i])))
                for i in mis:
                    add(col('miss', i), mass(vector(mis1[i])))
                    add(col('e', i), sum(mass(compose(z, vector(opp, y))) for y in allgroups[i]))
                    for j in ids:
                        add(col('w', i, j), ip(projected(off + i, z), projected(j, z)))
                v = vector(C, z) * 2 + vector(opp, z) * 2 + [(z, -L, 0)]
                a = gram([v] + [vector(hits1[i]) for i in hits] + [vector(mis1[i]) for i in mis])
                for i, row in enumerate(a):
                    for j, q in enumerate(row):
                        mat[i][j] += q
            direct.append(mat)
    for Y, opp in [(A, BCX), (BCX, A)]:

        def omit(v):
            return v + [(i, -a, -b) for z in Y for i, a, b in compose(z, v)]

        direct.append(
            [[t * s.P for t in rw] for rw in gram([omit(project(opp, g)) for g in groups])]
        )
    for i, grp in enumerate(groups):
        mat = Counter()
        for y in grp:
            cols = init + single_row(y)
            for j, targets in enumerate(groups):
                for record in s.rows.get(tuple(sorted((i, j))), []):
                    f = record['flags']
                    cols.append(vector([z for z in targets if y != z and profile(y, z) == f]))
            for a, r in enumerate(gram(cols)):
                for k, v in enumerate(r):
                    mat[a, k] += v * s.P
        keep = [
            a
            for a in range(len(cols))
            if a != 0 and not (i < s.first_r and a in (11, 12, 13)) and not (i >= s.first_r and a == 16)
        ]
        direct.append([[mat[a, k] for k in keep] for a in keep])
    if len(direct) != len(s.blocks):
        raise AssertionError('wrong number of Gram matrices')
    for k, m in enumerate(s.blocks):
        if [[val(q) for q in row] for row in m] != direct[k]:
            raise AssertionError(f'wrong entries in block {k} for {pq}')
    for k, row in enumerate(s.eq):
        if val(row):
            raise AssertionError(f'bad identity {k} for {pq}')
    print(f'{n=} {h=} {pq=} {marked=}  {len(s.eq)} identities and {len(direct)} Gram matrices checked')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to test assertions')
    for label, pq in cases():
        check(pq)
    for h in (5, 6, 7):
        for marked in (None, (0, 1)):
            check(None, n=2, h=h, marked=marked)
    for marked in ((3, 3), (0, 5), (2, 3), (1, 3), (3, 1)):
        check(None, n=3, h=7, marked=marked)
