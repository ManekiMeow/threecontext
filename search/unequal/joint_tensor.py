"""Tensor tests on the existing spectral pair moments. No new coordinates.

The two physical sides and all averaging conventions are those of joint_population.
Use after joint.extend or joint_density followed by joint_spectral.
"""

from collections import defaultdict
from itertools import combinations_with_replacement

from joint_spectral import bounds, degrees, pair, reversed_root, root
from unequal import Form


def diagonal(s, o, d):
    """Moments of p_i, 1, q_B(i), q_C(i), 1-9p_i, multiplied by 100."""

    def f(name):
        return root(s, o, d, name)

    def g(name):
        return root(s, *reversed_root(o, d), name)

    m, p, h = 100 * f("r"), 10 * f("t"), f("second")
    u, v, x, y = 100 * f("q"), 100 * g("q"), 10 * f("w"), 10 * g("w")
    return [
        [h, p, x, y, p - 9 * h],
        [m, u, v, m - 9 * p],
        [100 * f("diag"), 100 * f("diag_mix"), u - 9 * x],
        [100 * g("diag"), v - 9 * y],
        [m - 18 * p + 81 * h],
    ]


def off(s, o, p):
    """The same real quadratic data for distinct unit events."""

    def f(name):
        return pair(s, o, p, name)

    v = f("product")
    z = Form()
    if p.colours[1]:
        a = 100 * f("square") if p.edges else z
        b = z if p.edges else 100 * f("norm")
        return [
            [v, 10 * p.g[1][2], z, 10 * p.inner([2], p.proj(0, 2))],
            [a, z, z],
            [z, z],
            [b],
        ]
    u, vv = p.proj(0, 1), p.proj(0, 2)
    h = p.inner(u, p.proj(1, 2)) + p.inner(vv, p.proj(1, 1))
    return [
        [v, z, 10 * p.inner([2], u), 10 * p.inner([2], vv), 40 * h - 9 * v],
        [z, z, z, z],
        [100 * f("norm"), 100 * f("mix"), 100 * f("path_mix")],
        [100 * f("norm_other"), 100 * f("path_mix_other")],
        [100 * f("path_norm")],
    ]


def tables(s, mode):
    """Sum first over classes. Coordinates now refer to physical labels."""
    if mode not in ("full", "side", "four"):
        raise ValueError(mode)

    def label(order, home, d):
        x = order[home]
        if [b for b in order if b != x] != sorted({0, 1, 2} - {x}):
            d = d[::-1]
        if mode == "side":
            d = tuple(max(2, min(k, 4)) for k in d)
        if mode == "four":
            d = tuple(int(k >= 4) for k in d)
        return x, d

    shape = s.context_sizes
    table = defaultdict(lambda: defaultdict(Form))
    for x, a in enumerate(shape):
        for y in range(x, 3):
            cross = x != y
            order = (x, y, 3 - x - y) if cross else (x, *sorted({0, 1, 2} - {x}))
            o = tuple(shape[j] for j in order)
            idx = [0, 1, 0, 0, 0] if cross else [0, 1, 0, 0, 0, 4]
            for j, k in zip(order, (1, 1 if cross else 2, 3), strict=True):
                idx[2 + j] = k

            def add(L, R, w, M, idx=idx):
                row = table[L, R]
                for i, u in enumerate(idx):
                    for j, v in enumerate(idx[i:], i):
                        row[i, j].add(M[min(u, v)][abs(u - v)], w)

            for p in s.views[o].rows(int(cross)):
                L = label(order, 0, p.degree())
                R = label(order, int(cross), p.degree(1))
                if L <= R:
                    add(L, R, a * (shape[y] - int(not cross)), off(s, o, p))
            if not cross:
                for d in degrees(s.views[o]):
                    L = label(order, 0, d)
                    add(L, L, a, diagonal(s, o, d))
    return table


def apply(s, mode="side", *, charges=True):
    """Add and return labelled Hilbert-Schmidt Grams on all degree classes."""
    old = len(s.ids)
    table = tables(s, mode)
    labels = sorted({i for i, _ in table})
    high = bounds(s.context_sizes)[0]
    # Operators in the order J, I, P_0,P_1,P_2,S^2 (all full projections).
    forms = {}
    for i in range(3):
        forms["P", i] = {0: -1, 2 + i: 1}
        forms["Q", i] = {1: 1, 2 + i: -1}
    forms["F", 0] = {0: 60 - high, 1: high, 2: -20, 3: -20, 4: -20}
    main = list(forms)
    forms["T", 0] = {0: -1, 1: 1}  # multiply by high [same source] - 20 at each entry
    tests = list(combinations_with_replacement(forms, 2))
    if charges:
        forms["J", 0] = {0: 1}
        for i, k in enumerate(s.context_sizes):
            if k <= 9 or i != s.context_sizes.index(k):
                continue
            forms["M", i] = {5: 1}
            forms["N", i] = {0: 9 - k, 1: k - 9, 5: -1}
            more = [("M", i), ("N", i)]
            tests.extend(combinations_with_replacement(more, 2))
            tests.extend(
                (a, b) for a in more for b in main + [("J", 0)] if b != ("Q", i)
            )

    output = {}
    for a, b in tests:
        cols = labels
        for name, i in [a, b]:
            if name in ("M", "N"):
                cols = [v for v in cols if v[0] == i]
            if name == "Q":
                cols = [v for v in cols if v[0] != i]
        if not cols:
            continue
        co = defaultdict(int)
        for i, w in forms[a].items():
            for j, z in forms[b].items():
                co[min(i, j), max(i, j)] += w * z
        block = []
        for i, v in enumerate(cols):
            row = [block[j][i] for j in range(i)]
            for u in cols[i:]:
                scale = (high * int(v[0] == u[0]) - 20) ** ((a, b).count(("T", 0)))
                val = Form()
                for ij, c in co.items():
                    if c:
                        val.add(table[v, u][ij], c * scale)
                row.append(Form((k, t) for k, t in val.items() if t))
            block.append(row)
        s.blocks.append(block)
        output[a, b] = cols, block
    if len(s.ids) != old:
        raise ValueError("Install spectral pair moments first")
    return output
