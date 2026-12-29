"""Noncommuting products of the three projections at a root and cyclic traces."""

from collections import defaultdict
from functools import lru_cache
from itertools import groupby

from curvature import tables
from model import Form, total


def words(n):
    v = [""]
    for depth in range(n):
        v += [
            a + w
            for w in v
            if len(w) == depth
            for a in "abc"
            if w[:1] != a and not (a == "a" and not w)
        ]
    return v


@lru_cache(None)
def simplify(w):
    w = "".join(k for k, _ in groupby(w)).strip("a")
    return min(w, w[::-1])


@lru_cache(None)
def flip(w):
    return w.translate(str.maketrans("bc", "cb"))


@lru_cache(None)
def cyclic(w):
    w = "a" + w

    def names():
        for i in range(len(w)):
            v = w[i:] + w[:i]
            for z in [v, v[::-1]]:
                yield tuple(tuple(dict.fromkeys(z)).index(c) for c in z)

    return min(names())


def apply(s, *, dim=False):
    """Call after coupled(local=True), curvature and adjacent_mass."""
    data = tables(s)
    groups = defaultdict(dict)
    from coupled import pair_names

    for p in s.rows(0):
        d = p.degree()
        if d > d[::-1]:
            continue
        label, _ = pair_names(p, 0)
        z = p.counts[1][2], p.counts[2][2]
        # Focus on support and collisions, and the two forced orientations.
        G = (tuple(min(m, 2) for m in z), *(not u[0] for u in p.counts[1:]))
        vals = groups[d].setdefault(G, [Form() for _ in range(5)])
        b, c = [p.proj(0, a) for a in [1, 2]]
        rows = [
            p.inner([2], b),
            p.inner([2], c),
            p.inner(p.proj(1, 2), b),
            p.inner(p.proj(1, 1), c),
            2 * s.var("four", "product", (0, label)),
        ]
        for u, v in zip(vals, rows):
            u.add(v, 9)
    return build(s, data, groups, dim=dim)


def build(s, data, groups, *, dim=False, max_size=10):
    q, w, r, t, K, U, k, B = data
    deg = sorted(q)
    zero = Form()
    vals = {}
    used = set()

    @lru_cache(None)
    def entry(d, u):
        u = simplify(u)
        v = simplify(flip(u))
        d, u = min((d, u), (d[::-1], v))
        if (d, u) not in vals:
            e = d[::-1]
            known = {
                "": r[d],
                "b": q[d],
                "c": q[e],
                "bc": zero,
                "bab": K[d],
                "cac": K[e],
                "bac": U[d],
                "bcb": s.var("four", "C", d),
                "cbc": s.var("four", "C", e),
                "bcbc": s.var("four", "X", min(d, e)),
            }
            if u in known:
                val = known[u]
            else:
                val = s.var("four", "word", d, u)
            vals[d, u] = val
            used.add(u)
        return vals[d, u]

    def root(d):
        e = d[::-1]
        i, j = d

        def a(word):
            return entry(d, word)

        def bil(x, y):
            return a(x[::-1] + y)

        def F(x, y):
            return total(a(x[::-1] + b + y) for b in "abc")

        def L(x, y):
            return total(a(x[::-1] + b + c + y) for b in "abc" for c in "abc") - 3 * F(
                x, y
            )

        # 9P + 4E^2 = (2F-3)^2
        def T(x, y):
            return 4 * L(x, y) + 9 * bil(x, y)

        def gram(W, fn):
            return [[fn(x, y) for x in W] for y in W]

        def matrix(W, fn):
            s.blocks.append(gram(W, fn))

        W = words(3)
        f = t[d]  # 10p
        matrix(W, lambda x, y: 10 * bil(x, y) - f)
        low, high = (15 if dim else 0), (41 if max_size == 10 else 60)
        v = words(2)
        matrix(v, lambda x, y: 10 * high * bil(x, y) - 200 * F(x, y) + (60 - high) * f)
        if low:
            matrix(
                v, lambda x, y: 200 * F(x, y) - 10 * low * bil(x, y) - (60 - low) * f
            )
        # Trace at most max_size-9 in each context for 4E^2
        for b in "abc":
            W = ([b] if b != "a" else [""]) + [b + x for x in ["b", "c"] if b != x]
            matrix(
                W,
                lambda x, y: (
                    10 * (max_size - 9) * bil(x, y) - 10 * T(x, y) + (18 - max_size) * f
                ),
            )
        # support bound for neighbors, and complementary second projection
        for side, other, h, o in [("b", "c", i, d), ("c", "b", j, e)]:
            z = side + other
            if h == 1:
                s.eq.append(T(side, side) - q[o])
            else:
                s.pos.append(h * q[o] - T(side, side))
            s.pos.append((max_size - h) * bil(z, z) - T(z, z))
            # q D_B >= 4||E Pi_B g||^2, D_B = d_B - .9m
            qm = 8 * s.var("four", "qm", o, 1)
            s.pos.append(10 * h * q[o] - 9 * qm - 10 * T(side, side) + 9 * f)
            # H_A M_B mixed moment, including diagonal q-.9w
            s.eq.append(
                10 * T("", "a" + side) - 9 * f - 10 * k[o] - 10 * q[o] + 9 * w[o]
            )
        # trace on both neighbour sets, orthogonal by triangle freedom
        matrix(["b", "c"], lambda x, y: (i + j) * bil(x, y) - T(x, y))
        # H_A² moment using residual part on distinct partners
        h = 2 * s.var("d19", "half_second", d)
        s.eq.append(
            100 * (T("", "") + 4 * T("", "abc") + 4 * T("", "acb"))
            - 810 * f
            - 100 * B[d]
            - (100 * r[d] - 180 * f + 81 * h)
        )

    for d in deg:
        if d <= d[::-1]:
            root(d)

    # Identify cyclically equivalent words after summing over root degrees.
    classes = {}
    for u in sorted(used):
        name = cyclic(u)
        moment = total(entry(d, u) for d in deg)
        if name in classes:
            row = moment - classes[name]
            if any(row.values()):
                s.eq.append(row)
        else:
            classes[name] = moment
    if groups:
        pairs(s, entry, groups)
    return entry


def pairs(s, entry, groups):
    for d in sorted(groups):
        X = ["b", "c", "cb", "bc"]
        # A-part on other events k of b g, c g, cb g, bc g
        diag = [[Form() for _ in X] for _ in X]
        diag[0][0] = s.var("four", "diag", d)
        diag[1][1] = s.var("four", "diag", d[::-1])
        diag[0][1] = diag[1][0] = s.var("four", "diag_mix", d)
        g = [
            [entry(d, x[::-1] + "a" + y) - diag[i][j] for j, y in enumerate(X)]
            for i, x in enumerate(X)
        ]
        vals = list(groups[d].values())
        top = [row + [w[i] for w in vals] for i, row in enumerate(g)]
        for i, v in enumerate(vals):
            top.append(v[:4] + [v[4] if i == j else Form() for j in range(len(vals))])
        s.blocks.append(top)


def link(s, entry, G, N):
    for d in sorted(G):
        s.eq.append(10 * s.var("four", "comm_uz", d) - 10 * entry(d, "bacb"))
        s.eq.append(10 * s.var("four", "comm_uw", d) - 10 * entry(d, "babc"))
        if d not in N:
            continue
        W = {2: (("b", 1), ("ab", -1)), 3: (("c", 1), ("ac", -1)), 4: (("cb", 1),)}
        for i, left in W.items():
            for j, right in W.items():
                if i > j:
                    continue
                q = total(
                    10 * h * k * entry(d, x[::-1] + "b" + y)
                    for x, h in left
                    for y, k in right
                )
                s.eq.append(G[d][i][j] + N[d][i][j] - q)
