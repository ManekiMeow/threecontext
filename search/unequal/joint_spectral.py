"""Unequal-size fourth moments, squared defects and projection words.

The coordinates are real averages including profile/degree indicators.
See JOINT_SPECTRAL.md. Call apply on an unequal.Bank. Use pair_charge
separately after installing the incidence extension.
"""

from collections import defaultdict
from functools import cache

from joint_density import cap, key, product, second, square
from profiles import sym
from unequal import Form, total

# unequal installs the degree30 module path.
from rootwords import flip, simplify, words  # isort: skip


def reversed_root(o, d):
    a, b, c = o
    return (a, c, b), d[::-1]


def degrees(v):
    return sorted({p.degree() for p in v.pairs.values()})


def bounds(shape):
    """Upper bounds on 20 F off the state, and 4 Q. No dimension assumption."""
    return {
        (10, 10, 10): (41, 81),
        (10, 10, 11): (41, 88),
        (10, 10, 12): (41, 88),
        (10, 11, 11): (45, 89),
    }.get(tuple(sorted(shape)), (60, 8 * sum(shape)))


def pair(s, o, p, name):
    """Averaged scalar products. The partner is uniform in its sampling set."""
    if p.edges:
        if name == "square":
            return square(s.views[o], p)
        if name == "product":
            return product(s.views[o], p)
        raise KeyError(name)
    dest = p.colours[1]
    n = p.counts[1 + dest][2]
    m = 0 if dest else p.counts[2][2]
    side = -1
    if name in ("norm", "norm_other", "path_mix", "path_mix_other"):
        side = int(name.endswith("_other"))
        name = name.removesuffix("_other")
        if not (n, m)[side]:
            return Form()
    elif name == "mix":
        if not (n and m):
            return Form()
    elif name not in ("path_norm", "product"):
        raise KeyError(name)
    if dest and name.startswith("path"):
        raise KeyError(name)
    # Swapping the two unused contexts also swaps any distinguished one.
    label = min(
        (k[0], k[3], 1 - side if swap and side >= 0 else side)
        for k, _, swap in sym(o, dest, False, p.counts)
    )
    scale = 2 if name == "product" else 1
    return scale * s.var("spectral", "pair", name, dest, *label)


SCALE = {
    "r": 1,
    "t": 2,
    "q": 1,
    "w": 2,
    "m": 16,
    "y": 16,
    "K": 1,
    "U": 1,
    "C": 1,
    "diag": 1,
    "diag_mix": 1,
    "X": 1,
    "k": 4,
    "B": 16,
    "qm": 16,
    "qm_other": 16,
    "mass2": 128,
    "mass_mix": 128,
}
SYMMETRIC = {"r", "t", "U", "diag_mix", "X", "B", "mass_mix"}


def root(s, o, d, name):
    """Averages over a uniform root of ordered degree d, with no conditioning."""
    if name == "second":
        return second(s.views[o], d)
    if name in SYMMETRIC:
        o, d = min((o, d), reversed_root(o, d))
    return SCALE[name] * s.var("spectral", "root", name, o, d)


def word(s, o, d, u):
    """Real average <g_i, u g_i>, with letters in context order o."""
    u = simplify(u)
    e, h = reversed_root(o, d)
    if not u:
        return root(s, o, d, "r")
    if u == "bc":
        return Form()
    name = {
        "b": "q",
        "c": "q",
        "bab": "K",
        "cac": "K",
        "bac": "U",
        "bcb": "C",
        "cbc": "C",
        "bcbc": "X",
    }.get(u)
    if name is not None:
        if u[0] == "c":
            return root(s, e, h, name)
        return root(s, o, d, name)
    label = min((o, d, u), (e, h, simplify(flip(u))))
    return s.var("spectral", "word", *label)


def nonedge(s, o, p):
    """One same-context or nonadjacent cross-context pair, up to symmetry."""
    a, b, c = o
    dest = p.colours[1]
    n = p.counts[1 + dest][2]
    m = 0 if dest else p.counts[2][2]
    prod = pair(s, o, p, "product")
    u = pair(s, o, p, "norm")
    v = pair(s, o, p, "norm_other")
    g = pair(s, o, p, "mix")
    f, l, j = p.r, p.g[1][1], p.g[2][2]
    t1, t2 = cap(s.views[o], p.degree())
    t3, t4 = cap(s.views[(b, a, c) if dest else o], p.degree(1))
    s.pos.extend(
        [
            t2 * t4 * prod - t1 * t4 * j - t3 * t2 * l + t1 * t3 * f,
            t1 * j - t2 * prod,
            t3 * l - t4 * prod,
        ]
    )
    if n:
        s.pos.append(f - 4 * u)
    if m:
        s.pos.append(f - 4 * v)
    x = p.inner([2], p.proj(0, 1 + dest))
    if dest:
        if n:
            s.blocks.append([[prod, x], [x, u]])
        else:
            s.pos.append(prod)
        return
    y = p.inner([2], p.proj(0, 2))
    h = p.inner(p.proj(0, 1), p.proj(1, 2))
    k = p.inner(p.proj(0, 2), p.proj(1, 1))
    A = 40 * (h + k) - 9 * prod
    r = pair(s, o, p, "path_norm")
    alpha = pair(s, o, p, "path_mix")
    beta = pair(s, o, p, "path_mix_other")
    s.pos.append(100 * f - 90 * (l + j) + 81 * prod - 100 * r)
    s.blocks.append([[10 * l - 9 * prod, A], [A, 10 * j - 9 * prod]])
    s.pos.extend(16 * f - 9 * (l + j) + 54 * path for path in (h, k))
    block = [
        [10 * prod, 10 * x, 10 * y, A],
        [10 * x, 10 * u, 10 * g, 10 * alpha],
        [10 * y, 10 * g, 10 * v, 10 * beta],
        [A, 10 * alpha, 10 * beta, 10 * r],
    ]
    cols = [i for i, count in enumerate((1, n, m, 1)) if count]
    s.blocks.append([[block[i][j] for j in cols] for i in cols])


def couple(s, o):
    """Sum pair moments into root moments with the actual partner counts."""
    view = s.views[o]
    a, b, _ = o
    rows = defaultdict(lambda: defaultdict(Form))
    for dest in (0, 1):
        for p in view.rows(dest):
            d = p.degree()
            R = rows[d]
            if p.edges:
                R["q"].add(square(view, p), b)
                R["w"].add(view.energy[p.counts], b)
                R["y"].add(product(view, p), b)
                R["m"].add(p.g[2][2], b)
                continue
            if (o, dest, False, p.counts) == key(view, p):
                nonedge(s, o, p)
            prod = pair(s, o, p, "product")
            norm = pair(s, o, p, "norm")
            if dest:
                R["cross"].add(prod, b)
                R["other_C"].add(norm, b)
            else:
                R["r"].add(p.r)
                R["t"].add(p.g[1][1])
                R["same"].add(prod, a - 1)
                R["K"].add(norm, a - 1)
                R["U"].add(pair(s, o, p, "mix"), a - 1)
                R["k"].add(pair(s, o, p, "path_mix"), a - 1)
                R["B"].add(pair(s, o, p, "path_norm"), a - 1)
    for d, R in sorted(rows.items()):
        e, h = reversed_root(o, d)

        def get(name, d=d):
            return root(s, o, d, name)

        R["K"].add(get("diag"))
        R["U"].add(get("diag_mix"))
        for name in ("r", "t", "q", "w", "y", "m", "K", "U", "k", "B"):
            s.eq.append(get(name) - R[name])
        s.eq.extend(
            [
                root(s, e, h, "C") - R["other_C"],
                10 * get("t") - get("second") - R["same"],
                10 * get("t") - get("y") - R["cross"],
            ]
        )
        if (o, d) <= (e, h):
            root_gram(s, o, d)


def root_gram(s, o, d):
    e, h = reversed_root(o, d)

    def vals(*names):
        return [root(s, o, d, name) for name in names]

    r, t, H, L, U = vals("r", "t", "second", "diag_mix", "U")
    names = ("q", "w", "diag", "K", "C")
    q, w, diag, K, V = vals(*names)
    q1, w1, diag1, K1, V1 = [root(s, e, h, name) for name in names]
    s.blocks.append([[r, t, q, q1], [t, H, w, w1], [q, w, diag, L], [q1, w1, L, diag1]])
    s.pos.extend([L, q - diag - L, q1 - diag1 - L])
    s.blocks.append([[q - K, -1 * U], [-1 * U, q1 - K1]])
    z = Form()
    G = [[r, q, q1], [q, q, z], [q1, z, q1]]
    F = [
        [r + q + q1, 2 * q, 2 * q1],
        [2 * q, q + K + V, U],
        [2 * q1, U, q1 + K1 + V1],
    ]
    high, _ = bounds(s.context_sizes)
    s.blocks.append(
        [
            [10 * high * g + (60 - high) * t - 200 * f for g, f in zip(row, col)]
            for row, col in zip(G, F)
        ]
    )


def traces(s):
    """Traces over six physical orders and over full context projections."""
    sums = defaultdict(Form)
    for o, v in s.views.items():
        factor = o[0] * len(s.aut)
        for d in degrees(v):
            for name in ("q", "w", "K", "U", "C", "X", "k", "B", "r", "t", "second"):
                sums[name].add(root(s, o, d, name), factor)
    Q, Dstar, C, twice_X5 = [sums[n] for n in ("q", "K", "U", "X")]
    _, cap_Q4 = bounds(s.context_sizes)
    s.pos.append(cap_Q4 * s.one - 4 * Q)
    s.eq.extend(
        [
            C - sums["C"],
            10 * sums["k"] - 9 * sums["w"] - 80 * twice_X5 + 540 * s.one,
        ]
    )
    FT2 = (
        (sum(s.context_sizes) - 243) * s.one
        + 16 * Q
        - 16 * Dstar
        - 32 * C
        + 80 * twice_X5
    )
    Y = 100 * sums["r"] - 180 * sums["t"] + 81 * sums["second"] + 100 * sums["B"]
    s.pos.append(200 * FT2 - Y)
    return Q, Dstar, C, twice_X5


def pencil(s, o, d):
    """The local nonnegative weights t and cap(d) - t on six columns."""
    view = s.views[o]
    e, h = reversed_root(o, d)
    z = Form()

    def both(key):
        return root(s, o, d, key), root(s, e, h, key)

    r, t, H, X = (root(s, o, d, key) for key in ("r", "t", "second", "X"))
    a, b = cap(view, d)
    C, Cp = both("C")
    y, yp = both("y")
    wh, wk, wx = (view.var("twice", d, ij) for ij in ((3, 3), (4, 4), (7, 8)))

    def block(r, t, u, v, f, g, x):
        return [
            [u, z, z, f, z, t],
            [z, v, z, z, g, t],
            [z, z, r - u - v, -1 * f, -1 * g, -1 * t],
            [f, z, -1 * f, f, x, t],
            [z, g, -1 * g, x, g, t],
            [t, t, -1 * t, t, t, 10 * t],
        ]

    M = block(r, t, *both("q"), C, Cp, X)
    W = block(t, H, *both("w"), wh, wk, wx)
    s.blocks.append(
        [[a * g - b * f for g, f in zip(row, col)] for row, col in zip(M, W)]
    )
    s.blocks.append(W)
    for eta, weighted, other_y in ((C, wh, yp), (Cp, wk, y)):
        s.blocks.append(
            [
                [b * eta, b * weighted, b * t],
                [b * weighted, a * weighted, b * H],
                [b * t, b * H, b * (10 * t - other_y)],
            ]
        )


def partners(s, o, d, entry):
    """Resolve the other A events by common counts and private supports."""
    groups = {}
    for p in s.views[o].rows(0, d):
        label = (
            tuple(min(m[2], 2) for m in p.counts[1:]),
            *(not m[0] for m in p.counts[1:]),
        )
        values = groups.setdefault(label, [Form() for _ in range(5)])
        b, c = p.proj(0, 1), p.proj(0, 2)
        row = [
            p.inner([2], b),
            p.inner([2], c),
            p.inner(p.proj(1, 2), b),
            p.inner(p.proj(1, 1), c),
            pair(s, o, p, "product"),
        ]
        for u, v in zip(values, row):
            u.add(v, o[0] - 1)
    X = ["b", "c", "cb", "bc"]
    diagonal = [[Form() for _ in X] for _ in X]
    diagonal[0][0] = root(s, o, d, "diag")
    diagonal[1][1] = root(s, *reversed_root(o, d), "diag")
    diagonal[0][1] = diagonal[1][0] = root(s, o, d, "diag_mix")
    vals = list(groups.values())
    top = [
        [entry(x[::-1] + "a" + y) - diagonal[i][j] for j, y in enumerate(X)]
        + [w[i] for w in vals]
        for i, x in enumerate(X)
    ]
    for i, v in enumerate(vals):
        top.append(v[:4] + [v[4] if i == j else Form() for j in range(len(vals))])
    s.blocks.append(top)


def word_blocks(s, o, d, used):
    high, _ = bounds(s.context_sizes)
    e, h = reversed_root(o, d)

    @cache
    def entry(u):
        u = simplify(u)
        used.add((o, u))
        used.add((e, simplify(flip(u))))
        return word(s, o, d, u)

    def bil(x, y):
        return entry(x[::-1] + y)

    def F(x, y):
        return total(entry(x[::-1] + b + y) for b in "abc")

    def T0(x, y):
        g = total(entry(x[::-1] + b + c + y) for b in "abc" for c in "abc")
        return 4 * g - 12 * F(x, y) + 9 * bil(x, y)

    def matrix(W, fn):
        s.blocks.append([[fn(x, y) for y in W] for x in W])

    f, H, B = (root(s, o, d, key) for key in ("t", "second", "B"))
    matrix(words(3), lambda x, y: 10 * bil(x, y) - f)
    matrix(
        words(2), lambda x, y: 10 * high * bil(x, y) - 200 * F(x, y) + (60 - high) * f
    )
    for side, size in zip("abc", o):
        W = ([side] if side != "a" else [""]) + [side + x for x in "bc" if side != x]
        matrix(
            W,
            lambda x, y, size=size: (
                10 * (size - 9) * bil(x, y) - 10 * T0(x, y) + (18 - size) * f
            ),
        )
    for side, other, order, degree in (("b", "c", o, d), ("c", "b", e, h)):
        count = degree[0]
        q, k, w, qm = (root(s, order, degree, key) for key in ("q", "k", "w", "qm"))
        z = side + other
        if count == 1:
            s.eq.append(T0(side, side) - q)
        else:
            s.pos.append(count * q - T0(side, side))
        s.pos.append((order[1] - count) * bil(z, z) - T0(z, z))
        s.pos.append(10 * count * q - 9 * qm - 10 * T0(side, side) + 9 * f)
        s.eq.append(10 * T0("", "a" + side) - 9 * f - 10 * k - 10 * q + 9 * w)
    matrix(["b", "c"], lambda x, y: sum(d) * bil(x, y) - T0(x, y))
    s.eq.append(
        100 * (T0("", "") + 4 * T0("", "abc") + 4 * T0("", "acb"))
        - 810 * f
        - 100 * B
        - (100 * entry("") - 180 * f + 81 * H)
    )
    partners(s, o, d, entry)
    entry.cache_clear()


def cyclic(o, u):
    """Canonical real trace under cyclic shifts and size-preserving renamings."""
    w = "a" + simplify(u)
    sizes = dict(zip("abc", o))

    def candidates():
        for i in range(len(w)):
            v = w[i:] + w[:i]
            for z in (v, v[::-1]):
                letters = tuple(dict.fromkeys(z))
                yield (
                    tuple(sizes[c] for c in letters),
                    tuple(letters.index(c) for c in z),
                )

    return min(candidates())


def rootwords(s):
    used = set()
    deg = {o: degrees(v) for o, v in s.views.items()}
    for o in s.views:
        for d in deg[o]:
            if (o, d) <= reversed_root(o, d):
                word_blocks(s, o, d, used)
    classes = {}
    for o, u in sorted(used):
        name = cyclic(o, u)
        moment = o[0] * total(word(s, o, d, u) for d in deg[o])
        if name in classes:
            row = moment - classes[name]
            if any(row.values()):
                s.eq.append(row)
        else:
            classes[name] = moment


def apply(s, *, with_words=True):
    """Requires unequal.build(..., twice=True) and joint_density.apply(s)."""
    for o, v in s.views.items():
        couple(s, o)
        for d in degrees(v):
            # Unlike the equal-size model, twice defines both orientations.
            pencil(s, o, d)
    s.spectral_traces = traces(s)
    if with_words:
        rootwords(s)


def charge_group(s, g, u, v, b, c, edge):
    """g is 100 times a root average, with a SUM over the selected partners."""
    from pair_charge import dot

    cols = (
        (0 if edge else -1, 3, 2, 2, -2),
        (int(edge), -3, -2, 0, 2),
        (0 if edge else 3, -3, 0, -2, 0),
    )
    diag = (u - b - c, b, c)
    a = (-1, 1, 1)
    s.blocks.append(
        [
            [
                (diag[i] if i == j else Form()) - a[i] * a[j] * v - dot(g, x, y)
                for j, y in enumerate(cols)
            ]
            for i, x in enumerate(cols)
        ]
    )


def pair_charge(s):
    """Call after joint_incidence.apply. The scalar edge slack is already there."""
    from pair_charge import dot

    for o, view in s.views.items():
        b = o[1]
        for p in view.rows(1):
            if not p.edges or (o, 1, True, p.counts) != key(view, p):
                continue
            g = s.incidence_edges[o, p.degree(), p.degree(1)]
            y = product(view, p)
            z = dot(g, (0, 1, 0, 0, 0), (1, -9, -4, -4, 4))
            s.blocks.append([[10 * p.g[1][1] - 9 * y, z], [z, 10 * p.g[2][2] - 9 * y]])
        for d in degrees(view):
            e, h = reversed_root(o, d)
            k = d[0]
            r, t, m, y, q, qm = (
                root(s, o, d, x) for x in ("r", "t", "m", "y", "q", "qm")
            )
            qp, qpm = (root(s, e, h, x) for x in ("q", "qm_other"))
            edge = (
                100 * k * r - 90 * m,
                10 * k * t - 9 * y,
                100 * k * q - 90 * qm,
                100 * k * qp - 90 * qpm,
            )
            full = (100 * r, 10 * t, 100 * q, 100 * qp)
            other = tuple((b - 9) * x - z for x, z in zip(full, edge))
            charge_group(s, s.incidence_G[o, d], *edge, True)
            charge_group(s, s.incidence_N[o, d], *other, False)


FRAME_POLYNOMIAL = (0, 53, 0, -170, -43, 151, 50)


@cache
def expand(coefficients):
    """Expand p(2F-3I) from the right, reducing projection products."""
    layer = {"": 1}
    out = defaultdict(int)
    for c in coefficients:
        nxt = defaultdict(int)
        for u, weight in layer.items():
            out[simplify(u)] += c * weight
            nxt[u] -= 3 * weight
            for b in "abc":
                v = u if u[:1] == b else b + u
                nxt[v] += 2 * weight
        layer = nxt
    return tuple(sorted((u, v) for u, v in out.items() if v))


def frame_trace(s, coefficients):
    """Twice the trace of F p(2F-3I) restricted to the state complement."""
    terms = expand(tuple(coefficients))
    result = (-6 * sum(w for _, w in terms)) * s.one
    for o, v in s.views.items():
        factor = len(s.aut) * o[0]
        for d in degrees(v):
            for u, w in terms:
                result.add(word(s, o, d, u), factor * w)
    return result


def frame_cut(s):
    """Add the sharp polynomial cut for two tens and an eleven or twelve."""
    shape = tuple(sorted(s.context_sizes))
    if shape not in ((10, 10, 11), (10, 10, 12)):
        return
    r = shape[2] - 10
    size = len(s.ids)
    moment = frame_trace(s, FRAME_POLYNOMIAL)
    assert len(s.ids) == size, "Call frame_cut only after rootwords"
    s.pos.append(2 * (191 - 27 * r) * s.one - moment)


def rank_cut(s):
    """A rank lower bound on the squared Frobenius norm of ATA."""
    for o, v in s.views.items():
        a, b, c = o
        m = min(b, c)
        if b > c or a <= m:
            continue
        row = Form()
        for d in degrees(v):
            for name, weight in (("r", 100), ("t", -180), ("second", 81), ("B", 100)):
                row.add(root(s, o, d, name), a * weight)
        bound = (a - m) * (m - 1) + (m - 9) ** 2
        s.pos.append((m - 1) * row - 100 * bound * s.one)


def population_projections(s, mode="full"):
    """Compress the three projections to sums of centered degree classes.

    Grouping follows joint_population.rows. No new coordinates are needed
    after apply. Use mode='side' to keep the largest Gram order at most 40.
    """
    from joint_population import rows

    if mode not in ("full", "side"):
        raise ValueError(mode)
    shape = s.context_sizes
    _, centre = rows(s, mode)
    groups = [sorted({u for u, _ in centre if u[0] == side})[:-1] for side in range(3)]
    kept = [k for group in groups for k in group]
    if not kept:
        return

    def label(order, side, d):
        x = order[side]
        if [i for i in order if i != x] != sorted({0, 1, 2} - {x}):
            d = d[::-1]
        if mode == "side":
            d = tuple(max(2, min(k, 4)) for k in d)
        return x, d

    # G[x,u,v] = <W_u, P_x W_v>. For classes u,v in X,
    # H[u,v] = <P_y W_u, P_z W_v>, y < z the other two labels.
    G, H = defaultdict(Form), defaultdict(Form)
    for x, a in enumerate(shape):
        order = x, *sorted({0, 1, 2} - {x})
        o = tuple(shape[i] for i in order)
        v = s.views[o]
        for p in v.rows(0):
            i, j = (label(order, 0, p.degree(h)) for h in (0, 1))
            if i not in groups[x] or j not in groups[x]:
                continue
            prod = pair(s, o, p, "product")
            for k in (1, 2):
                m = p.inner([2], p.proj(0, k))
                G[order[k], i, j].add(10 * m - prod, a * (a - 1))
            h = p.inner(p.proj(0, 1), p.proj(1, 2))
            H[i, j].add(10 * h - prod, a * (a - 1))
        for d in degrees(v):
            i = label(order, 0, d)
            if i not in groups[x]:
                continue
            t2 = second(v, d)
            for k, u in ((1, (o, d)), (2, reversed_root(o, d))):
                G[order[k], i, i].add(10 * root(s, *u, "w") - t2, a)
            H[i, i].add(t2, -a)
        for y in range(x + 1, 3):
            z = 3 - x - y
            order = x, y, z
            o = a, shape[y], shape[z]
            for p in s.views[o].rows(1):
                i, j = (label(order, h, p.degree(h)) for h in (0, 1))
                if i not in groups[x] or j not in groups[y]:
                    continue
                m = p.inner([2], p.proj(0, 2))
                prod = pair(s, o, p, "product")
                G[z, i, j].add(10 * m - prod, a * shape[y])

    def base(i, j):
        return centre[min(i, j), max(i, j)]

    def projection(x, i, j):
        if x in (i[0], j[0]):
            return base(i, j)
        return G[x, min(i, j), max(i, j)]

    def gram(keys, fn):
        return [[fn(i, j) for j in keys] for i in keys]

    high, _ = bounds(shape)
    for x in range(3):
        if shape.index(shape[x]) != x:
            continue
        y, z = sorted({0, 1, 2} - {x})
        # The class Gram projected onto X and onto its orthogonal complement.
        other = [k for k in kept if k[0] != x]
        s.blocks.append(gram(kept, lambda i, j, x=x: projection(x, i, j)))
        if other:
            s.blocks.append(
                gram(other, lambda i, j, x=x: base(i, j) - projection(x, i, j))
            )
        if not groups[x]:
            continue

        # All W classes, followed by their two projections from X.
        cols = [(None, k) for k in kept] + [(p, k) for p in (y, z) for k in groups[x]]

        def entry(left, right):
            p, i = left
            q, j = right
            if p is None and q is None:
                return base(i, j)
            if p is None or q is None or p == q:
                return projection(q if p is None else p, i, j)
            return H[i, j] if p < q else H[j, i]

        block = gram(cols, entry)
        s.blocks.append(block)
        owners = [k[0] if p is None else p for p, k in cols]
        s.blocks.append(
            [
                [
                    ((high if u == v else 0) - 20) * value
                    for v, value in zip(owners, line)
                ]
                for u, line in zip(owners, block)
            ]
        )
