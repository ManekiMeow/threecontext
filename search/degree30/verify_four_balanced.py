"""Check the exact exclusions for the two disjoint triples."""
from collections import defaultdict
from itertools import product
from math import lcm
from pathlib import Path
import gzip
import json

from model import Form, total
from verify import residual
from verify_reverse_limit import ReverseFive, H, J, D, B, gram, inner, endpoint_bound


# (column group, number of nonleaf neighbours, number in S).
# Optional fourth entry fixes the number in R1. None accepts any count.
STAGES = [
    (D, 1, None), (H, 1, None), (D, 8, None),
    (D, 7, None), (H, 7, None), (D, 6, None), (H, 6, None),
    (D, 5, 3), (D, 5, 0), (H, 5, 3), (H, 5, 1), (H, 5, 0),
    (D, 5, 2, 0), (D, 5, 2, 1), (D, 5, 1), (H, 5, None),
]


def matches(pattern, t, d, both=False):
    side, k, a, *r = pattern
    if t != side or sum(d) != k or (a is not None and d[0] != a):
        return False
    return not r or d[1] == r[0] or (both and d[2] == r[0])


class Balanced(ReverseFive):
    def __init__(s, stage):
        s.stage = stage
        super().__init__((3, 3), n=3, h=8)
        s.opposite()
        s.difference()
        s.strengthen()
        if stage < len(STAGES):
            count = total(z[0] for t, tab in enumerate(s.table)
                          for d, z in tab.items() if matches(STAGES[stage], t, d))
            s.pos.append(count - s.one)

    def allowed(s, t, d):
        return not any(matches(k, t, d, both=True) for k in STAGES[:s.stage])

    def strengthen(s):
        """Bessel for each column after reflecting the C vectors."""
        for t, tab in enumerate(s.table):
            for d, (num, mass, w, e, g) in tab.items():
                f = s.cols[t][d][2]
                base = total(e) + 4*total(f[:s.k])
                anchor = g[s.k, s.k] + 4*f[s.k]
                s.pos.append(9*num - 9*base - 25*anchor)

    def difference(s):
        """Contract each partner via D = Pi_A - Pi_B."""
        for i in s.I:
            base = [('f', k) for k in range(7)] + [('r', k) for k in range(10)]

            def top(a, b):
                u, k = a
                v, l = b
                if u == v == 'f':
                    return s.N[i]*s.G[k][l]
                if v == 'f':
                    return top(b, a)
                if u == 'f':
                    return s.G[k][s.ix(i, l)]
                den, d = s.mom['diag', i, min(k, l), max(k, l)]
                return (s.sc // den)*d

            g = gram(base, top)
            width = len(g)

            def insert(t, col):
                for a, row in enumerate(g):
                    row.append(col[a] if a < width else Form())
                g.append(col + [Form()]*(len(g)-width) + [t])

            for j in s.I:
                p, r = ('z', 'y') if i > j else ('y', 'z')
                for row in s.rows.get(tuple(sorted((i, j))), []):
                    e = row['entry']

                    def entry(u, k):
                        h = (u if u == 'f' else p, k)
                        return s.sc * (e(h, (r, 2)) + e(h, (r, 5))
                                       - e(h, (r, 8)) - e(h, (r, 9)))

                    insert(s.sc*e((r, 0), (r, 0)), [entry(u, k) for u, k in base])
            for L, R, U, x in [([2, 5], [8, 9], 0, 'r'), ([4], [6], 1, 'f')]:
                col = [total(top(j, (x, z)) for z in L) - total(top(j, (x, z)) for z in R)
                       for j in base]
                insert(top((x, U), (x, U)), col)
            keep = [k for k in range(len(g)) if any(any(e.values()) for e in g[k])]
            s.blocks.append(gram(keep, lambda a, b: g[a][b]))

    def opposite(s):
        """Keep both labelled J-columns through all B projectors."""
        p, q = s.pq
        off = s.k + 2
        bits = (1, 2)
        groups = range(s.k + 1)
        origins = {}

        def register(key, indices, weight=1):
            origins[key] = (indices, weight)

        register('psi', [0])
        register('b', [2])
        register('x', [1])
        register('bx', [6])
        for i in s.I:
            register(('c', i), [s.ix(i, 0)])
            register(('a', i), s.Gopp(D, i))
            register(('d', i), [s.ix(i, 8)])
            register(('bb', i), [s.ix(i, 9)])
            register(('k', i), [s.ix(i, 7)])
        register(('a', s.k), [4])
        for i, k in enumerate(bits, 1):
            register(('j', k), [s.ix(i, 4)], s.N[i])
            register(('jb', k), [s.ix(i, 6)], s.N[i])
        scale = lcm(p, q)**2

        def orig(a, b):
            u, m = origins[a]
            v, n = origins[b]
            return (scale // (m*n))*inner(s.G, u, v)

        R = s.sc*scale
        tags = [(kind, k) for k in bits for kind in ('j', 'jb')]
        Xs = [('c', i) for i in s.I] + ['x']
        A = [('a', i) for i in groups]
        data = {}
        for d, (num, mass, w, e, g) in s.table[D].items():
            g2 = s.cols[D][d][0]

            def adjacent(k):
                return all(not (d[i] and s.Jsets[i] & k) for i in s.I)

            good = tuple(k for k in bits if adjacent(k))
            ids = [i for i in s.I if d[i]] + [
                off+i for i in groups if i == s.k or d[i] < s.N[i]
            ]
            new = [off*2+j for j, (kind, k) in enumerate(tags) if k in good]
            g3 = defaultdict(Form)
            for i, j in product(ids, repeat=2):
                g3[i, j] = g2[i, j]
            for j in new:
                for i in ids + [a for a in new if a <= j]:
                    g3[i, j] = g3[j, i] = s.var('jd', d, j, i)
                s.eq.append(total(g3[j, i] for i in s.I)
                            - total(g3[j, off+i] for i in groups))
            if new:
                s.blocks.append(gram(ids[:-1]+new, lambda i, j: g3[i, j]))
            s.pos.append(num - total(g3[off*2+2*j, off*2+2*j] for j in range(2)))

            def indices(a):
                if a in tags:
                    return [off*2+tags.index(a)]
                if a in Xs:
                    return [Xs.index(a)]
                if a in A:
                    return [off+A.index(a)]
                if a == 'psi':
                    return list(s.I)
                if a in ('b', 'bx'):
                    return []
                kind, i = a
                if kind == 'bb':
                    return []
                if kind == 'd':
                    return [i]
                assert kind == 'k'
                return list(s.I)*d[i]

            data[d] = g3, good, {a: indices(a) for a in origins}

        def via_d(a, b):
            return total(g3[i, j] for g3, good, idx in data.values()
                         for i in idx[a] for j in idx[b])

        # Project onto the single ray b.
        def parts(a):
            if a == 'psi':
                return [('b', 1)]
            if a == 'x':
                return [('bx', 1)]
            if a in [('c', 0), ('bb', 0)]:
                return [('b', 1), ('bx', -1)]
            if a in tags or a in ('b', 'bx'):
                return [(a, 1)]
            if a in A and 0 < a[1] < s.k:
                return [(a, 1)]
            return []

        Q = defaultdict(Form)
        keep = [a for a in origins if parts(a) == [(a, 1)]]
        for i, a in enumerate(keep):
            for b in keep[i:]:
                v = orig(a, b) if a in ('b', 'bx') or b in ('b', 'bx') else R*s.var('jb', a, b)
                Q[a, b] = Q[b, a] = v
        for a in keep:
            s.eq.append(total(Q[a, b] for b in A) - Q[a, 'b'])
            s.eq.append(total(Q[a, ('j', k)] for k in bits) - Q[a, 'b'])
        s.blocks.append(gram(keep, lambda a, b: Q[a, b]))

        def rem(a, b):
            return (orig(a, b) - R*via_d(a, b)
                    - total((i*j)*Q[u, v] for u, i in parts(a) for v, j in parts(b)))

        for a in origins:
            if a not in A+Xs+tags:
                for b in tags:
                    s.eq.append(rem(a, b))
        s.blocks.append(gram(Xs+A+tags, rem))
        for bit in bits:
            adj = [d for d, (_, good, _) in data.items() if bit in good]
            for i in s.I:
                if i and not s.Jsets[i] & bit:
                    s.pos.append(total(d[i]*s.table[D][d][0] for d in adj) - s.N[i]*s.one)
            s.pos.append(total(s.table[D][d][0] for d in adj) - s.one)
            v = sum(s.N[i] for i in s.I if s.Jsets[i] & bit)
            s.pos.append((8-v)*s.one - total(s.table[D][d][0] for d in adj))
        s.eq = [z for z in s.eq if any(z.values())]


def bound(s, k):
    return 9 if k[0] in ('jd', 'jb') else endpoint_bound(s, k)


def check(stage, cert):
    s = Balanced(stage)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0))*bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f'Stage {stage} lacks strict separation')
    print(f'{stage}   {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {c+error}')


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('four_balanced.json.gz'), 'rt') as stream:
        certificates = json.load(stream)
    for stage, cert in zip(range(len(STAGES)+1), certificates, strict=True):
        check(stage, cert)
