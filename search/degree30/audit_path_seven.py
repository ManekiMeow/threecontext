"""Audit the local identities against an indefinite Hermitian form."""

import random
from itertools import combinations, product

from verify_path_seven import SevenPath, Split, EXTENDED


def check(k0, m0, h0, level=None, reflected=False):
    # Edges of a triangle-free example. Each pair is connected.
    a = [0, *range(6, 15)]
    b = [3, 4, 5, *range(15, 22)]
    c = [1, 2, *range(22, 30)]
    rows = (a, b, c)
    edges = {(0, 1), (0, 2), (1, 3), (2, 4), (2, 5)}
    edges.add((1, 4))

    def add(i, j):
        if i > j:
            i, j = j, i
        edges.add((i, j))

    def adjacent(i, j):
        return (min(i, j), max(i, j)) in edges

    for i in b[3:]:
        add(i, 0)
    if reflected:
        for v, pat in zip(
            a[1:],
            [(1, 2)] * k0
            + [(1, 5)] * m0
            + [(2, 3)] * h0
            + [(4,), (3, 5), (4,), (3, 4), (4, 5), (4,), (3, 5)],
        ):
            for j in pat:
                add(v, j)
            for l in [15 + (v - 6) % 7, 15 + (v - 5) % 7]:
                add(v, l)
        L, J, Q = 6 + k0, 6 + k0 + m0, 6 + k0 + m0 + h0
        for w, pat in zip(
            c[2:],
            [
                (L, J, Q),
                (L, J + 1),
                (L, Q),
                (J + h0 - 1, Q),
                (Q, Q + 2),
                (J, Q + 1),
                (L + m0 - 1, Q + 2),
                tuple(range(6, L)) + tuple(range(Q, 15)),
            ],
        ):
            for v in pat:
                add(w, v)
            for u in b:
                if not any(adjacent(v, u) for v in pat):
                    add(w, u)
    elif level is None:
        for i, mask in enumerate([0, 0, 2, 4, 0, 1, 2, 4]):
            for j in range(3):
                if mask >> j & 1:
                    add(22 + i, 3 + j)
            for j in [i, i + 1]:
                add(22 + i, 15 + j % 7)
        for v, pat in zip(
            a[1:],
            [(1, 2)] * k0
            + [(1, 5)] * m0
            + [(2, 3)] * h0
            + [(4,), (3, 5), (4,), (3, 4), (4, 5), (4,), (3, 5)],
        ):
            for j in pat:
                add(v, j)
            for l in [15 + (v - 6) % 7, 15 + (v - 5) % 7]:
                add(v, l)
            for w in c[2:]:
                if not any(adjacent(v, j) and adjacent(j, w) for j in b):
                    add(v, w)
    else:
        assert (k0, m0, h0) == (1, 3, 3)
        for v, pat in zip(
            a[1:], [(1, 2)] + [(1, 5)] * 3 + [(2, 3)] * 3 + [(4,), (4, 3) if level else (4,)]
        ):
            for j in pat:
                add(v, j)
            add(v, 15 + (v - 6) % 7)
        for w, pat in zip(
            c[2:],
            [
                (7, 10, 13),
                (6, 8, 14),
                (6, 11, 13),
                (6, 9, 12),
                (7, 11, 14),
                (8, 10, 13),
                (9, 12, 14),
                (6, 13, 14),
            ],
        ):
            for v in pat:
                add(w, v)
            for u in b:
                if not any(adjacent(v, u) for v in pat):
                    add(w, u)
    assert not any(
        adjacent(i, j) and adjacent(i, k) and adjacent(j, k) for i, j, k in product(*rows)
    )
    # Fix t_i and assign Gaussian integer perturbations with exact
    # row and column sums by elimination along a spanning tree.
    rand = random.Random(23)
    mass = {}
    for row in rows:
        t = [rand.randint(83, 96) for _ in row[:-1]]
        t.append(900 - sum(t))
        mass.update({i: x / 100 for i, x in zip(row, t)})
    inner = {(i, i): mass[i] for i in mass}
    for left, right in combinations(rows, 2):
        part = left + right
        q = part[:1]
        parent = {}
        for i in q:
            for j in part:
                if j not in q and adjacent(i, j):
                    parent[j] = i
                    q.append(j)
        assert len(q) == 20, (k0, m0, h0, level, part, set(part) - set(q))

        def put(i, j, v):
            inner[i, j] = v
            inner[j, i] = v.conjugate()

        for i, j in product(left, right):
            if adjacent(i, j) and parent.get(i) != j and parent.get(j) != i:
                put(i, j, (rand.randrange(-4, 5) + 1j * rand.randrange(-3, 4)) / 13)
        for i in q[:0:-1]:
            put(i, parent[i], mass[i] - sum(inner.get((i, j), 0) for j in part if j != i))
        for i in part:
            assert abs(sum(inner.get((i, j), 0) for j in part) - 2 * mass[i]) < 1e-10

    def vec(name, k):
        def label(i):
            return k if i == 6 else i

        if not name:
            return [(i, 1) for i in a]
        i = label(name[0])
        if len(name) == 1:
            return [(i, 1)]
        m = name[1]
        targets = rows[-m - 1] if m < 0 else [label(m)]
        return [(j, inner[j, i] / mass[j]) for j in targets if (j, i) in inner]

    def dot(v, w):
        return sum(x.conjugate() * y * inner.get((i, j), 0) for i, x in v for j, y in w).real

    def match(p, k):
        return p == tuple(sorted(i for i in range(6) if adjacent(k, i)))

    if reflected:
        from verify_unique_seven import Reflected

        s = Reflected(k0, m0, h0)
    else:
        s = SevenPath(k0, m0, h0) if level is None else Split(k0, m0, h0, level)
    xs = [0] * len(s.ids)
    xs[0] = 1
    ext = list(range(22, 30))
    classes = [
        (0,),
        a[1 : 1 + k0],
        a[1 + k0 : 1 + k0 + m0],
        a[1 + k0 + m0 : 1 + k0 + m0 + h0],
        a[1 + k0 + m0 + h0 :],
        (1,),
        (2,),
        ext,
        tuple(range(15, 22)),
        (3,),
        (4,),
        (5,),
    ]

    def co(v):
        return [(k, 1) for k in v]

    def proj(v, tg):
        return [(j, sum(inner.get((j, i), 0) * x for i, x in v) / mass[j]) for j in tg]

    def flag(u, v):
        return tuple(
            min(s.cap, sum(adjacent(u, w) and adjacent(v, w) for w in row))
            for row in [ext, classes[8]]
        )

    def f0(l):
        if l == -1:
            return co(a)
        if l == 0:
            return co([0])
        g, k = l
        return proj(co([0]), classes[g]) if k else co(classes[g])

    def yy(v, l):
        if l == -2:
            return co([v])
        g, k = l
        vs = [u for u in classes[g] if adjacent(u, v)]
        return proj(co([v]), vs) if k else co(vs)

    for name, i in s.ids.items():
        if not i:
            continue
        side, *args = name
        if side == "sev":
            if i == s.offset:
                xs[i] = 1
                continue
            side, pat, v, w = args
            bank = [
                k
                for k in (
                    [None]
                    if side is None
                    else rows[side][1 if side == 0 else 3 if side == 1 else 2 :]
                )
                if k is None or match(pat, k)
            ]
            xs[i] = sum(dot(vec(v, k), vec(w, k)) if v or w else 1 for k in bank)
        elif side == "T":
            xs[i] = sum(mass[z] for z in classes[args[0]])
        elif side in ("M", "aux"):
            g, d, *keys = args
            targets = [
                x
                for x in classes[g]
                if tuple(sum(adjacent(x, z) for z in row) for row in classes[:5]) == d
            ]

            def root(l):
                u = co(classes[l % 5])
                if l >= 5:
                    u = proj(u, c if g > 7 else b)
                return proj(u, targets)

            if keys == ["c"]:
                xs[i] = len(targets)
            elif keys[0] == "e":
                xs[i] = sum(
                    abs(inner.get((z, x), 0)) ** 2 / mass[x]
                    for x in targets
                    for z in classes[keys[1]]
                )
            elif keys[0] == "M":
                idx = keys[1]
                xs[i] = sum(
                    mass[z]
                    for x in targets
                    for z in classes[idx % 5]
                    if adjacent(x, z) == (idx < 5)
                )
            else:
                xs[i] = dot(root(keys[-2]), root(keys[-1]))
        elif side == "G":
            tag = args[0]
            if len(tag) == 2:
                xs[i] = dot(f0(tag[0]), f0(tag[1]))
            elif tag[0] in (1, 2, 3, 4):
                xs[i] = sum(dot(yy(v, tag[1]), yy(v, tag[2])) for v in classes[tag[0]])
            else:
                xs[i] = sum(dot(f0(tag[0]), yy(v, tag[2])) for v in classes[tag[1]])
        elif side == "AP":
            m, n, fl, z, *keys = args
            for u, v in product(classes[m], classes[n]):
                if u == v or flag(u, v) != fl:
                    continue

                def targets(g, m):
                    return [x for x in classes[g] if adjacent(x, u) + 2 * adjacent(x, v) == m]

                def rp(lt):
                    g, m, r = lt
                    tg = targets(g, m)
                    return proj(co([[0], [0], [u], [v]][r]), tg) if r else co(tg)

                if z == "c":
                    val = 1
                elif z == "t":
                    val = mass[[0, u, v][keys[0]]]
                elif z == "n":
                    val = len(targets(*keys))
                elif z == "mix":
                    val = dot(rp(keys[0]), rp(keys[1]))
                else:
                    val = dot(rp((z, keys[0], keys[1])), rp((z, keys[0], keys[2])))
                xs[i] += val
        else:
            raise ValueError(name)
    if reflected:
        # Rebuild the reflected partner Gram blocks from their vectors.
        def rb(p, side):
            return [(i, 2 * f) for i, f in proj(p, side)] + [(i, -f) for i, f in p]

        m = len(s.blocks) - 2 * len(s.I[1:])
        for side in (c, b):
            for i in s.I[1:]:
                b0 = s.blocks[m]
                m += 1
                X = [[0] * len(b0) for _ in b0]
                for y in classes[i]:
                    top = [yy(y, p) if j else f0(p) for j, p in s.names if j in (0, i) and p != -1]
                    rest = []
                    for (u, v), q in s.pairs.items():
                        if i not in (u, v):
                            continue
                        other = v if u == i else u
                        for typ in q:
                            rest.append(
                                rb(
                                    co(
                                        [
                                            z
                                            for z in classes[other]
                                            if z != y and flag(y, z) == typ.flag
                                        ]
                                    ),
                                    side,
                                )
                            )
                    rest.extend([rb(co([0]), side), rb(co([y]), side)])
                    cols = top + rest
                    assert len(cols) == len(b0)
                    for j, p in enumerate(cols):
                        for z, t in enumerate(cols):
                            X[j][z] += dot(p, t)
                err = max(
                    abs(X[j][k] - sum(xs[l] * z for l, z in q.items()))
                    for j, row in enumerate(b0)
                    for k, q in enumerate(row)
                )
                assert err < 1e-8, (m, err)

    err = max(abs(sum(xs[i] * x for i, x in row.items())) for row in s.eq)
    print(k0, m0, h0, level, len(s.eq), err)
    if err > 1e-8:
        for j, row in enumerate(s.eq):
            if abs(sum(xs[i] * x for i, x in row.items())) > 1e-8:
                print(j, list(row.items())[-3:])
        raise ValueError("Nonzero identity")


if __name__ == "__main__":
    for case in sorted(EXTENDED):
        check(*case)
    for level in (0, 1):
        check(1, 3, 3, level)
    for case in [(0, 2, 3), (0, 3, 3), (1, 2, 2)]:
        check(*case, reflected=True)
