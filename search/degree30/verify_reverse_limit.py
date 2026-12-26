"""Check the integer certificates excluding a leaf of reverse degree five.

The pair model keeps x,b and two more rows of C, with all weights scaled
by nine. The unsplit case covers h=7. For h=8 the groups keep the exact
contacts to both A-neighbours of b. Run with Python 3.10+.
"""

from itertools import product, combinations_with_replacement
from collections import defaultdict
from math import lcm
from pathlib import Path
import gzip
import json
from verify import residual
from model import System, Form, total

H, J, D, B = 0, 1, 2, 3  # A-neighbours of x, A-neighbours of b, B minus b, b
K, X, Y, Z, U = 0, 1, 2, 3, 4  # cell sum; projections of x,y,z,b
zero = Form()


def gram(labels, entry):
    return [[entry(a, b) for b in labels] for a in labels]


def inner(g, a, b):
    return total(g[i][j] for i in a for j in b)


def canon(p, q):
    return min(p, q), max(p, q)


class ReverseFive(System):
    """The unsplit case has h=7. A pair (p,q) specifies the h=8 groups."""

    def __init__(s, pq=None, *, n=4, h=None, marked=None):
        """Use n neighbours of b outside x and h neighbours of x in A."""
        super().__init__()
        if h is None:
            h = 8 if pq else 7
        s.n = n
        s.h = h
        s.N = (n, 9 - n)
        # Indices below first_r are the groups in S. Optionally
        # distinguish a row or subdivide S and R by a column.
        s.first_r = 1
        if marked is not None:
            a, b = {'S': (1, 0), 'R': (0, 1)}.get(marked, marked)
            if pq is not None or n != 3 or h != 7 or not (0 <= a <= 3 and 0 <= b <= 6):
                raise ValueError("unexpected marked-row case")
            s.N = tuple(v for v in (a, 3-a, b, 6-b) if v)
            s.first_r = 2 if 0 < a < 3 else 1
        s.pq = pq
        s.Jsets = None
        if pq is not None:
            p, q = pq
            assert h == 8 and p <= q and q and p + q <= 9 - n
            r = 9 - n - p - q
            subsets = [(n, 0), (p, 1), (q, 2), (r, 3)]
            s.N = tuple(t for t, a in subsets if t)
            s.Jsets = tuple(a for t, a in subsets if t)
            s.Jdegrees = [tuple(t if m & a else 0 for t, m in zip(s.N, s.Jsets)) for a in [1, 2]]
        s.k = len(s.N)
        s.I = range(s.k)
        s.M = (h, 10 - h, 9, 1)
        s.table = [s.middle(t) for t in range(4)]
        s.mom = {}
        s.rows = {}
        for i, j in sorted(combinations_with_replacement(s.I, 2), key=lambda p: (p[0] == p[1], p)):
            if i == j and s.N[i] <= 1:
                continue
            s.whole(i, j)
        s.aggregate()
        s.col()
        s.ineq()
        s.eq = [e for e in s.eq if any(e.values())]
        s.pos = [e for e in s.pos if any(e.values())]
        s.bes()

    def allowed(s, t, d):
        """Hook for constraints specific to a subcase."""
        return True

    def middle(s, t):
        """For each column: counts, masses, projections of x or b and group sums."""
        table = {}
        for d in product(*(range(v + 1) for v in s.N)):
            if not s.allowed(t, d):
                continue
            if not 1 <= sum(d) + int(t in (H, B)) <= 8:
                continue
            if t == H and not sum(d):
                continue
            if t == J and any(d[:s.first_r]):
                continue
            if t == J and s.pq and d not in s.Jdegrees:
                continue
            if t == B and d != s.N[:s.first_r] + (0,) * (s.k - s.first_r):
                continue

            def var(*key):
                return s.var('m', t, d, *key)

            num = s.one if t == B else var('count')
            if t == J and s.pq:
                num = s.Jdegrees.count(d) * s.one
            # The final two indices are x,b.
            groups = (
                [a for a in s.I if d[a]]
                + ([s.k] if t in (H, B) else [])
                + ([s.k + 1] if t == J else [])
            )
            g = defaultdict(Form)
            for i, j in combinations_with_replacement(groups, 2):
                g[i, j] = g[j, i] = var(i, j)
            s.blocks.append(gram(groups, lambda a, b: g[a, b]))
            w = [total(g[i, j] for j in range(s.k + 1)) for i in range(s.k + 2)]
            mass = total(w[: s.k + 1])
            e = [g[i, i] if d[i] < 2 else var('energy', i) for i in s.I]
            for i in s.I:
                if d[i] >= 2:
                    s.pos.append(d[i] * e[i] - g[i, i])
            s.pos.extend([num - mass, 44 * mass - 3 * num, num - total(e) - g[s.k, s.k]])
            if t == J:
                s.pos.append(num - g[s.k + 1, s.k + 1])
            degree = sum(d) + int(t in (H, B))
            if degree == 1:
                s.pos.append(9 * num - 25 * mass)
            if degree == 2:
                s.pos.append(14 * num - 15 * mass)
            table[d] = num, mass, w, e, g
        s.eq.append(total(row[0] for row in table.values()) - s.M[t] * s.one)
        return table

    def whole(s, i, j):
        """Cross-profile identities from counting y,z through each middle column."""
        n = s.N[i]
        m = s.N[j]
        δ = int(i == j)
        # flags for a common contact in H, J, D
        rng = lambda t: range(2) if t != J or (i >= s.first_r and not s.pq) else [0]
        flags = list(product(*[rng(t) for t in range(3)]))
        data = [s.profile(i, j, f) for f in flags]
        s.rows[i, j] = data
        s.eq.append(total(v['r'] for v in data) - n * (m - δ) * s.one)

        def val(key):
            return total(v['mom'].get(key, zero) for v in data)

        for t, table in enumerate(s.table):
            for mask in range(4):
                if t == D and mask == 0:
                    continue
                if t == J and ((i < s.first_r and mask & 1) or (j < s.first_r and mask & 2)):
                    continue
                if t == B and mask != int(i < s.first_r) + 2 * int(j < s.first_r):
                    continue
                ref = defaultdict(Form)
                for d, (num, mass, w, e, g) in table.items():
                    a = d[i] if mask & 1 else n - d[i]
                    b = d[j] if mask & 2 else m - d[j]
                    c = int(δ and mask in (0, 3))
                    p = a * (b - c)
                    if not p:
                        continue
                    ref[-1, -1] = ref[-1, -1] + p * num
                    ref[K, K] = ref[K, K] + p * mass
                    for y, k, q in [(Y, i, b - c), (Z, j, a - c)]:
                        if mask & (1 << (y - Y)):
                            ref[K, y] = ref[K, y] + q * w[k]
                            ref[y, y] = ref[y, y] + q * e[k]
                    if mask == 3:
                        ref[Y, Z] = ref[Y, Z] + g[i, j] - δ * e[i]
                    if t != D:
                        x, a0 = (U, s.k + 1) if t == J else (X, s.k)
                        ref[K, x] = ref[K, x] + p * w[a0]
                        ref[x, x] = ref[x, x] + p * g[a0, a0]
                        for y, k, q in [(Y, i, b - c), (Z, j, a - c)]:
                            if mask & (1 << (y - Y)):
                                u, v = canon(y, x)
                                ref[u, v] = ref[u, v] + q * g[k, a0]
                for key in sorted(
                    set(ref).union(
                        *(
                            set((u, v) for t1, m1, u, v in z['mom'] if t1 == t and m1 == mask)
                            for z in data
                        )
                    )
                ):
                    s.eq.append(val((t, mask, *key)) - ref[key])
        fixed = data[0]['fixed']
        roots = data[0]['roots']

        def sm(a, b):
            return total(v['entry'](a, b) for v in data)

        def marginal(key, value, weight):
            if key in s.mom:
                w, x = s.mom[key]
                s.eq.append(w * value - weight * x)
            else:
                s.mom[key] = (weight, value)

        for a, b in combinations_with_replacement(range(len(fixed)), 2):
            marginal(('fixed', a, b), sm(('f', a), ('f', b)), n * (m - δ))
        for u, v, side in [(i, j, 'y'), (j, i, 'z')]:
            k = s.N[v] - δ
            for a in range(len(fixed)):
                for b in range(len(roots)):
                    marginal(('mixed', u, a, b), sm(('f', a), (side, b)), k)
            for a, b in combinations_with_replacement(range(len(roots)), 2):
                marginal(('diag', u, a, b), sm((side, a), (side, b)), k)
        for a, b in product(range(len(roots)), repeat=2):
            marginal(('cross', i, j, a, b), sm(('y', a), ('z', b)), 1)
        s.F = len(fixed)
        s.R = len(roots)

    def profile(s, i, j, flags):
        """One Gram sum, on x,b,y,z and the cells in each context.

        Masks 1,2 are private to y,z and mask 3 sees both. Values X,Y,Z,U
        refer to the vectors of x,y,z,b projected onto the given cell.
        K always denotes the sum of the vectors in a cell.
        """

        def var(*key):
            return s.var('p', i, j, flags, *key)

        r = var('r')
        t = [9 * r, var('tx'), var('ty'), var('tz')]
        s.pos.extend(
            [r, 44 * t[X] - 3 * r, 9 * r - 25 * t[X], r - t[Y], r - t[Z], total(t[1:]) - 2 * r]
        )
        # Four roots, up to 12 indices each in H and J, four in {b},
        # seven in D (the empty mask is omitted).
        g = [[zero] * 39 for _ in range(39)]

        def put(a, b, v):
            g[a][b] = g[b][a] = v

        for a in range(4):
            put(0, a, t[a])
            put(a, a, t[a])
        cells = {}
        mom = {}
        size = 4
        for T in (B, H, J, D):
            for mask in range(4):
                if T == J and ((i < s.first_r and mask & 1) or (j < s.first_r and mask & 2)):
                    continue
                if T == B and mask != int(i < s.first_r) + 2 * int(j < s.first_r):
                    continue
                jm = s.pq and T == J
                if jm:
                    js = sum(
                        int(mask == ((1 if s.Jsets[i] & a else 0) + (2 if s.Jsets[j] & a else 0)))
                        for a in (1, 2)
                    )
                    if not js:
                        continue
                if T != B and not jm and not flags[T] and mask == 3:
                    continue
                hits = (
                    ([X] if T in (H, B) else [U] if T == J else [])
                    + ([Y] if mask & 1 else [])
                    + ([Z] if mask & 2 else [])
                )
                if T == D and not mask:
                    continue
                cols = {}
                for a in [K] + hits:
                    cols[a] = size
                    size += 1
                cells[T, mask] = cols
                if jm:
                    num = js * r
                elif T == B:
                    num = r
                else:
                    num = var('n', T, mask)
                if mask == 3 and T != B:
                    s.pos.append(num - flags[T] * r)
                mom[T, mask, -1, -1] = num
                for a, b in combinations_with_replacement(sorted(cols), 2):
                    q = var('g', T, mask, a, b)
                    put(cols[a], cols[b], q)
                    mom[T, mask, a, b] = q
                mass = g[cols[K]][cols[K]]
                s.pos.extend([num - mass, mass - num + r, 44 * mass - 3 * num])
                for a in cols:
                    put(0, cols[a], g[cols[K]][cols[a]])
                    for u in [X, Y, Z]:
                        put(u, cols[a], g[cols[u]][cols[a]] if u in cols else zero)
                if T == B:
                    bvec = cols[K]
                    t.append(mass)
                elif T == J:
                    for a in cols:
                        put(bvec, cols[a], g[cols[U]][cols[a]])
        for (u, m1), p in cells.items():
            if u not in (H, J):
                continue
            for (v, m2), q in cells.items():
                if v == B and u == J:
                    for a, b in product(p, q):
                        if b != K:
                            put(p[a], q[b], var('w', p[a], q[b]))
                if v != D or m1 & m2:
                    continue
                for a, b in product(p, q):
                    put(p[a], q[b], var('w', p[a], q[b]))

        def by(T, k, mask=0):
            return [
                c[k] for (t1, m), c in cells.items() if T == t1 and k in c and m & mask == mask
            ]

        def q(T, mask, idx):
            return mom.get((T, mask, idx, idx), zero)

        def cnt(T, cond):
            return total(q(T, m, -1) for m in range(4) if cond(m))

        for T in range(3):
            mass = total(q(T, m, 0) for m in range(4))
            count = cnt(T, lambda m: True)
            if T != D:
                s.eq.append(count - s.M[T] * r)
                s.pos.append(mass - (s.M[T] - 1) * r)
            else:
                s.pos.extend(
                    [
                        s.M[T] * r - count,
                        (s.M[T] * r - count) - (9 * r - t[U] - mass),
                        9 * r - t[U] - mass,
                    ]
                )
        # row degrees and private cells
        for l, v in enumerate((i, j)):
            bit = 1 << l
            for group in [(H, J), (B, D)]:
                d = total(cnt(T, lambda m: m & bit) for T in group)
                s.pos.append(d - (2 if H in group else 3) * r)
                if s.n == 4 and B in group and not v:
                    s.pos.append(d - 4 * r)
                s.pos.append(total(q(T, bit, -1) for T in group) - r)
                s.pos.append(8 * r - d)
                if H in group:
                    if v < s.first_r:
                        s.pos.append((s.h - 1) * r - d)
                    else:
                        s.pos.append(cnt(J, lambda m: m & bit) - r)
        for a in [X, Y, Z, U]:
            for group in [(H, J)] + ([] if a == U else [(D, B)]):
                s.eq.append(total(g[0][q] for T in group for q in by(T, a)) - t[a])
        drop = by(J, K)[0]
        for a in range(size):
            s.eq.append(total(g[a][b] for b in by(H, K) + by(J, K)) - g[a][0])
        # B_Psi and omitted D00 are implicit. Fixed and individual labels
        fixed = [[0], [X], [bvec], by(H, K), by(H, X), by(J, U), by(B, X)]

        def root(k):
            bit = 1 << (k - Y)
            return [[k]] + [
                by(T, a, bit)
                for T, a in [
                    (H, K),
                    (H, k),
                    (H, X),
                    (J, K),
                    (J, k),
                    (J, U),
                    (D, K),
                    (D, k),
                    (B, k),
                ]
            ]

        roots = root(Y)
        keep = {'f': fixed, 'y': roots, 'z': root(Z)}

        def entry(a, b):
            return inner(g, keep[a[0]][a[1]], keep[b[0]][b[1]])

        active = [k for k in range(size) if k != drop]
        s.blocks.append(gram(active, lambda a, b: g[a][b]))
        return dict(
            r=r, t=t, entry=entry, fixed=fixed, roots=roots, mom=mom, flags=flags, cells=cells
        )

    def aggregate(s):
        """Gram on fixed vectors and sums over each row group.

        The factor p clears the division by the number of partners of a
        given row. Entries of the fixed block require both group sizes.
        """
        p = lcm(*(w for w, q in s.mom.values()))

        def val(k):
            if k not in s.mom:
                return zero
            den, z = s.mom[k]
            assert p % den == 0
            return (p // den) * z

        labels = [(-1, k) for k in range(s.F)] + [(i, k) for i in s.I for k in range(s.R)]

        def entry(a, b):
            (i, k), (j, l) = sorted((a, b))
            if i == j == -1:
                return val(('fixed', k, l))
            if i == -1:
                return val(('mixed', j, k, l))
            if i == j:
                return val(('diag', i, k, l)) + val(('cross', i, j, k, l))
            return val(('cross', i, j, k, l))

        g = gram(labels, entry)

        def ix(i, k):
            return labels.index((i, k))

        for row in g:

            def sm(k):
                return total(row[ix(i, k)] for i in s.I)

            s.eq.append(row[ix(-1, 1)] + sm(0) - row[0])
            s.eq.append(row[ix(-1, 6)] + sm(9) - row[ix(-1, 2)])
            s.eq.append(row[ix(-1, 4)] + sm(2) - row[ix(-1, 3)])
            s.eq.append(sm(5) + row[ix(-1, 3)] - row[0])
            s.eq.append(sm(8) + row[ix(-1, 2)] - row[0])
        active = [ix(-1, k) for k in range(s.F)]
        for i in s.I:
            for k in range(9):
                if i < s.first_r and k in (4, 5, 6):
                    continue
                if i == s.k - 1 and k in (0, 2, 5, 8):
                    continue
                active.append(ix(i, k))
        s.blocks.append(gram(active, lambda a, b: g[a][b]))
        s.G = g
        s.P = s.sc = p

    def ineq(s):
        """Additional degree, defect and mass inequalities."""
        for (i, j), rows in s.rows.items():
            for row in rows:
                t, r = row['t'], row['r']
                mom = row['mom']

                def q(T, m, k=-1):
                    return mom.get((T, m, k, k), zero)

                # stronger disjoint pair
                if not any(row['flags']) and j >= s.first_r and (not s.pq or not (s.Jsets[i] & s.Jsets[j])):
                    s.pos.extend(9 * r - 9 * t[a] - t[b] for a, b in [(Y, Z), (Z, Y)])
                # reverse degree fixed conditions
                if s.n == 4:
                    for side, group in ((0, i), (1, j)):
                        bit = 1 << side
                        for targets, limit in [
                            ((H, J), 4 + int(bool(group))),
                            ((B, D), 5 - int(bool(group))),
                        ]:
                            s.pos.append(
                                limit * r
                                - total(q(T, m) for T in targets for m in range(4) if m & bit)
                            )
                # two residual B supports see at least four, neither can contain the other
                s.pos.append(total(q(D, m) for m in range(1, 4)) - 4 * r)
                # two events total degrees ≤ 9
                for bit in (1, 2):
                    s.pos.append(
                        9 * r - total(q(T, m) for T in range(4) for m in range(4) if m & bit)
                    )
        # At most two of the nine rows have degree two on the A side.
        degree_H = total(sum(d) * row[0] for T in (H, J) for d, row in s.table[T].items())
        s.pos.append(degree_H - 25 * s.one)
        # Sector inequality, using the lower bound on neighbouring mass.
        for T, tab in enumerate(s.table):
            for d, (z, t, w, e, g) in tab.items():
                k = sum(d)
                # Nonleaf rows have total deficit ≤ .36, or use the leaf too.
                l = 25 * k - (0 if T in (H, B) else 9)
                if l > 75:
                    s.pos.append(l * (225 - l) * z - 25 * (225 + 3 * l) * t)

    @staticmethod
    def ix(i, k):
        return 7 + 10 * i + k

    def Gopp(s, T, i):
        # projections Π_B or Π_A of group sums onto opposite side of T
        if T in (H, J):
            return [s.ix(i, 8), s.ix(i, 9)] if i < s.k else [6]
        return [s.ix(i, 2), s.ix(i, 5)] if i < s.k else [4]

    def col(s):
        """Project the opposite context group vectors onto single columns."""
        Xidx = [s.ix(i, 0) for i in s.I] + [1]
        Yidx = range(s.k + 1)
        off = s.k + 2
        n = s.N + (1,)
        t_group = [s.G[i][i] for i in Xidx]  # scaled by s.sc
        s.cols = []
        for T, tab in enumerate(s.table):
            data = {}
            for d, (num, mass, w, e, g) in tab.items():
                r = d + (int(T in (H, B)),)

                def var(*keys):
                    return s.var('col', T, d, *keys)

                hits = [i for i in Yidx if r[i]]
                misses = [i for i in Yidx if r[i] < n[i]]
                groups = hits + ([s.k + 1] if T == J else [])
                g2 = defaultdict(Form)
                for i, j in product(groups, repeat=2):
                    g2[i, j] = g[i, j]
                for i in misses:
                    # W_i = P_α Π_opposite X_i; sum over i = f_α
                    for j in groups + [k + off for k in misses if k <= i]:
                        g2[i + off, j] = g2[j, i + off] = var('w', i, j)
                idx = groups + [i + off for i in misses]
                for k in idx:
                    s.eq.append(
                        total(g2[k, i] for i in hits) - total(g2[k, i + off] for i in misses)
                    )
                s.blocks.append(
                    gram([u for u in idx if u != off + misses[-1]], lambda a, b: g2[a, b])
                )
                V = [total(g2[j, i + off] for j in hits) for i in Yidx]
                # hit & miss groups in C, orthogonal
                M = [zero] * (s.k + 1)
                N = [zero] * (s.k + 1)
                for i in hits:
                    M[i] = var('hit', i)
                for i in misses:
                    N[i] = var('miss', i)
                s.eq.append(total(M + N) - 9 * num)
                for j, arr in enumerate((M, N)):
                    for i in (hits if j == 0 else misses):
                        k = r[i] if j == 0 else n[i] - r[i]
                        if i == s.k:
                            s.pos.extend([44 * arr[i] - 3 * num, 9 * num - 25 * arr[i]])
                        else:
                            s.pos.extend([25 * arr[i] - (25 * k - 9) * num, k * num - arr[i]])
                    s.pos.append(
                        25 * total(arr[: s.k])
                        - (25 * ((sum(n[: s.k]) - sum(d)) if j else sum(d)) - 9) * num
                    )
                # V_z projected onto C; hit coefficient W_i; miss coefficient 2 V_i
                vals = [w[i] for i in hits] + [2 * V[i] for i in misses]
                z = [M[i] for i in hits] + [N[i] for i in misses]
                s.blocks.append(
                    [[mass] + vals]
                    + [
                        [v] + [u if i == j else zero for j, u in enumerate(z)]
                        for i, v in enumerate(vals)
                    ]
                )
                # Column energy on projections of non-row vertices
                eng = [
                    (
                        zero
                        if i not in misses
                        else g2[i + off, i + off] if n[i] - r[i] == 1 else var('e', i)
                    )
                    for i in Yidx
                ]
                for i in misses:
                    if n[i] - r[i] >= 2:
                        s.pos.append((n[i] - r[i]) * eng[i] - g2[i + off, i + off])
                data[d] = g2, V, eng, M, N
            s.cols.append(data)
        # matching fixed and aggregate vectors
        for T, data in enumerate(s.cols):
            m = s.M[T]
            for i in Yidx:
                s.eq.append(
                    s.sc * total(M[i] + N[i] for g2, V, eng, M, N in data.values())
                    - m * t_group[i]
                )
                a = s.Gopp(T, i)

                def match(v, index):
                    s.eq.append(s.sc * v - inner(s.G, index, a))

                K = [[3], [0, 3], [0, 2], [2]][T]
                v = total(V[i] for g2, V, eng, M, N in data.values())
                if T in (H, B):
                    match(v, K)
                else:
                    s.eq.append(s.sc * v - inner(s.G, [0], a) + inner(s.G, K[1:], a))
                if T in (H, J, B):
                    b = {H: 4, J: 5, B: 6}[T]
                    k = s.k + 1 if T == J else s.k
                    match(total(g2[k, i + off] for g2, V, eng, M, N in data.values()), [b])
                for j in s.I:
                    if T == B:
                        K = [2] if j < s.first_r else []
                    else:
                        K = [s.ix(j, (1, 4, 7)[T])]
                    u = total(d[j] * V[i] for d, (g2, V, eng, M, N) in data.items())
                    if T == B:
                        match(u, s.N[j] * K)
                    else:
                        match(u, K)
                    match(
                        total(g2[j, i + off] for g2, V, eng, M, N in data.values()),
                        [s.ix(j, (2, 5, 8, 9)[T])],
                    )
        for pair in [(H, J), (D, B)]:
            # projection contraction summed over columns
            def opp(i, j):
                return total(row[0][i + off, j + off] for T in pair for row in s.cols[T].values())

            def p(i):
                return s.Gopp(pair[0], i)

            s.blocks.append(gram(s.I, lambda i, j: inner(s.G, p(i), p(j)) - s.sc * opp(i, j)))
            for i in s.I:
                E = total(row[3][i] for T in pair for row in s.table[T].values())
                eV = total(row[2][i] for T in pair for row in s.cols[T].values())
                # Projected reflected vectors:  f'_y = 2 Π_op f_y − f_y
                # sum of omitted energy ≥ energy of omitted sum / n_i
                reflect = total(
                    g2[i, i] + 4 * g2[i + off, i + off] - 4 * g2[i, i + off]
                    for T in pair
                    for g2, V, eng, M, N in s.cols[T].values()
                )
                s.pos.append((n[i] - 1) * t_group[i] + s.sc * (reflect - n[i] * (E + 4 * eV)))

    def bes(s):
        """Project the fixed and single-row vectors on all partner classes."""
        for i in s.I:
            base = [('f', j) for j in range(7)] + [('r', j) for j in range(10)]
            # ψ,fx,fb,K_H,L_Hx,L_Jb,L_bx; W_y
            q = s.N[i]

            def top(a, b):
                u, k = a
                v, l = b
                if u == 'f' and v == 'f':
                    return q * s.G[k][l]
                if v == 'f':
                    return top(b, a)
                if u == 'f':
                    return s.G[k][s.ix(i, l)]
                den, d = s.mom['diag', i, min(k, l), max(k, l)]
                return (s.sc // den) * d

            g = gram(base, top)
            # all partner vectors by group and flag
            parts = []
            for j in s.I:
                rows = s.rows.get(tuple(sorted((i, j))), [])
                p, r = ('z', 'y') if i > j else ('y', 'z')
                for row in rows:
                    e = row['entry']
                    t = e((r, 0), (r, 0))
                    c = [e((u if u == 'f' else p, k), (r, 0)) for u, k in base]
                    parts.append((t, c))
            b = len(g)
            for k, (t, c) in enumerate(parts):
                for a in range(b):
                    g[a].append(s.sc * c[a])
                for a in range(b, len(g)):
                    g[a].append(zero)
                g.append([s.sc * x for x in c] + [zero] * k + [s.sc * t])
            # psi=sum C, skip one common anchor row to improve conditioning
            keep = [k for k in range(len(g)) if k != 0 and any(any(e.values()) for e in g[k])]
            s.blocks.append(gram(keep, lambda a, b: g[a][b]))


def endpoint_bound(s, k):
    """Termwise upper bounds, before weighting by residual coefficients."""
    t, *args = k
    if t == 'm':
        T, d, q, *more = args
        if q == 'count':
            return s.M[T]
        if q == 'energy':
            return s.N[more[0]]
        n = s.N + (1, 1)
        return max(n[q], n[more[0]])
    if t == 'col':
        T, d, q, i, *more = args
        n = s.N + (1,)
        if q == 'hit':
            return s.M[T] * ((d + (int(T in (H, B)),))[i])
        if q == 'miss':
            return s.M[T] * (n[i] - (d + (int(T in (H, B)),))[i])
        if q == 'e':
            return n[i]
        return max(n)
    if t == 'p':
        i, j, f, q, *extra = args
        r = s.N[i] * (s.N[j] - (i == j))
        if q == 'n':
            return s.M[extra[0]] * r
        if q == 'g':
            T, m, a, b = extra
            if a:
                return r
            if b:
                return r * 3
            return r * s.M[T]
        if q == 'w':
            cells = next(v['cells'] for v in s.rows[i, j] if v['flags'] == f)
            names = {v: (T, u) for (T, m), p in cells.items() for u, v in p.items()}
            a, b = [names[l] for l in extra]
            return r * (1 if a[1] and b[1] else 3 if a[1] or b[1] else 9)
        return r
    raise KeyError(k)


def cases():
    """All allowed counts (p,q) up to exchange of the two J columns."""
    yield "h7", None
    for p in (0, 1, 2):
        for q in range(max(p, 1), min(5, 6 - p)):
            yield f"{p}{q}", (p, q)


def check(label, pq, cert):
    """Bound each coefficient error by the corresponding variable bound."""
    s = ReverseFive(pq)
    c, rem = residual(s, cert)
    error = sum(abs(rem.get(i, 0)) * endpoint_bound(s, k) for k, i in s.ids.items() if i)
    if c + error >= 0:
        raise ValueError(f"{label} lacks strict separation")
    print(f"{label}  {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {c+error}")


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("reverse_limit.json.gz"), "rt") as stream:
        certs = json.load(stream)
    for label, pq in cases():
        check(label, pq, certs[label])
