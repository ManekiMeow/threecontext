"""Incidence sums and paths with ordered, possibly unequal context sizes.

Call apply(s) on an unequal.Bank built with twice=True. See JOINT_SWAPPED.md
for the normalizations. In particular every change of root in a sum uses
the full number of ordered samples for the corresponding view.
"""

from collections import defaultdict
from math import lcm

from unequal import Form, total


def clip(d):
    return tuple(min(4, max(3, i)) for i in d)


def swap_key(p, dest):
    h = p.degree(1)
    return (
        h if not dest else (0, h[1]),
        tuple(v[2] for v in p.counts[1 + dest :]),
        clip(p.degree()),
    )


def swap_rows(s, o, dest):
    """The first event i lies in A, the second j in A or B. Sum over X=B or C."""
    a, b, c = o
    x, j = (c, b) if dest else (b, a)
    samples = a * (j - int(not dest))
    v = s.views[o]
    # The edge view has z in X first, j second and d_A(z) at offset dest.
    w = s.views[x, j, a if dest else c]
    common, private = defaultdict(Form), defaultdict(Form)
    rhs = Form() if dest else -10 * s.one
    den = lcm(*range(1, x + 1))
    for p in w.rows(1):
        if not p.edges:
            continue
        d, h = p.degree()[dest], p.degree(1)
        key = (0, h[0]) if dest else h
        e = w.energy[p.counts]
        common[key].add(e, den * x * j * (d - int(not dest)))
        private[key].add(e, den * x * j * (a - d))
        rhs.add(e, x * j * d)
    # Off-diagonal terms of the squared norm, counting common A neighbours.
    for p in s.views[x, a, b if dest else c].rows(0):
        m = p.counts[1][2]
        if m:
            rhs.add(p.inner([2], p.proj(0, 1 + dest)), x * (x - 1) * m)
    if not dest:
        mix = -10 * s.one
        for p in s.views[b, c, a].rows(1):
            m = p.counts[2][2]
            if m:
                mix.add(p.inner([2], p.proj(0, 2)), b * c * m)

    table = defaultdict(lambda: [Form() for _ in range(3)])
    for p in v.rows(dest):
        t, left, right = table[swap_key(p, dest)]
        t.add(p.g[2][2])
        left.add(p.inner([2], p.neighbours(1 + dest)))
        if not dest:
            right.add(p.inner([2], p.neighbours(2)))
    by_degree = defaultdict(Form)
    for key, (t, left, right) in table.items():
        h, counts, d = key
        m = counts[0]
        n = 0 if dest else counts[1]
        k = h[dest]
        flip = ((a, c, b), (h[::-1], counts[::-1], d[::-1]))
        f = s.var("swap", o, dest, key, "norm") if m else Form()
        g = s.var("swap", flip[0], dest, flip[1], "norm") if n else Form()
        u = Form()
        if m and n:
            order, label = min((o, key), flip)
            u = s.var("swap", order, dest, label, "mix")
        if dest or (o, key) <= flip:
            block = [[t, left, right], [left, f, u], [right, u, g]]
            ids = [i for i, present in enumerate((True, m, n)) if present]
            if len(ids) > 1:
                s.blocks.append([[block[i][j] for j in ids] for i in ids])
        if m:
            common[h].add(f, -samples * (den // m))
        if k > m:
            private[h].add(t - 2 * left + f, -samples * (den // (k - m)))
        else:
            assert k == m
            s.eq.append(f - t)
        rhs.add(f, -samples)
        if dest:
            by_degree[d].add(f, b)
        else:
            mix.add(u, -samples)
    s.eq.append(rhs)
    if not dest:
        s.eq.append(mix)
    s.pos.extend(common.values())
    s.pos.extend(private.values())
    return by_degree


def swap_twice(s, o, by_degree):
    """Project S_B(i) onto C, grouping the C columns by common B count."""
    a, b, c = o
    v, w = s.views[o], s.views[a, c, b]
    first = len(s.ids)
    edges = defaultdict(Form)
    groups = defaultdict(lambda: defaultdict(lambda: [Form() for _ in range(3)]))
    for p in v.rows(1):
        if p.edges:
            edges[p.degree()].add(p.inner(p.neighbours(1), p.proj(1, 2)), b)
    for p in w.rows(1):
        if p.edges:
            continue
        key = (p.counts[2][2], min(4, p.degree(1)[1]))
        x, y, t = groups[p.degree()[::-1]][key]
        x.add(p.inner([2], p.neighbours(2)), c)
        y.add(p.inner([2], p.proj(0, 2)), c)
        t.add(p.g[2][2], c)
    for d in sorted({p.degree() for p in v.rows(0)}):
        h = edges[d]
        by_degree[clip(d[::-1])].add(h, -1)
        g, k = (v.var("twice", d, pair) for pair in ((1, 3), (3, 3)))
        columns = list(groups[d].values())
        block = [[h, g] + [u[0] for u in columns], [g, k] + [u[1] for u in columns]]
        block.extend(
            [x, y] + [t if i == j else Form() for i in range(len(columns))]
            for j, (x, y, t) in enumerate(columns)
        )
        s.blocks.append(block)
    if first != len(s.ids):
        raise ValueError("Build with twice=True before applying the swapped projections")
    s.eq.extend(by_degree.values())


def swapped(s):
    for o in s.views:
        a, b, c = o
        swap_rows(s, o, 0)
        by_degree = swap_rows(s, o, 1)
        swap_twice(s, (a, c, b), by_degree)


def path_key(d, e, m, equal):
    left, right = (tuple(min(4, i) for i in degree) for degree in (d, e))
    return (*sorted((left, right)), m) if equal else (left, right, m)


def pathcov(s):
    """The endpoints of each path belong to distinct contexts, as in round 10."""
    from joint_density import cap, key, second

    W = defaultdict(Form)
    seen = set()
    for o, v in s.views.items():
        a, b, c = o
        z, t = defaultdict(Form), defaultdict(Form)
        for p in v.rows(0):
            t[p.degree()].add(p.g[1][1])
        for p in v.rows(1):
            if not p.edges:
                continue
            d = p.degree()
            coeff, den = cap(v, d)
            e = s.views[b, a, c].energy[p.renamed(True, False).counts]
            mark = key(v, p)
            value = s.var("path_edge", mark)
            if mark not in seen:
                x = p.g[1][2]
                s.blocks.append([[p.r, x], [x, value]])
                seen.add(mark)
            s.pos.append(coeff * e - den * value)
            z[d].add(e, b)
            W[o, d].add(value, b)
        for d in t:
            coeff, den = cap(v, d)
            slack = d[0] * W[o, d] - second(v, d)
            s.pos.extend((slack, coeff * (d[0] * z[d] - t[d]) - den * slack))

    for o, v in s.views.items():
        a, b, c = o
        if b > c:
            continue
        table = defaultdict(lambda: [Form() for _ in range(3)])
        for p in s.views[b, c, a].rows(1):
            m = p.counts[2][2]
            if not m:
                continue
            j = p.cell(2, 3)
            label = path_key(p.degree(), p.degree(1), m, b == c)
            r, x, t = table[label]
            r.add(p.r, m)
            x.add(p.g[1][j] + p.g[2][j])
            t.add(p.g[j][j])
        totals = [Form() for _ in range(3)]
        for d in sorted({p.degree() for p in v.rows(0)}):
            k, l = d
            h = second(v, d)
            totals[0].add(l * W[o, d] + k * W[(a, c, b), d[::-1]] + 2 * h, a)
            totals[1].add(h, a * (l + k))
            totals[2].add(h, a * l * k)
        for label, (r, x, t) in table.items():
            f, g, h = [2 * a * s.var("path_cov", o, label, i) for i in range(3)]
            s.blocks.append([[r, x, t], [x, f, g], [t, g, h]])
            for residual, value in zip(totals, (f, g, h)):
                residual.add(value, -b * c)
        s.eq.extend(totals)


def group(d):
    """The first degree of each endpoint points toward the centre."""
    if d[0] <= 2:
        return 0
    if d[1] <= 2:
        return 1
    return 2 if d == (3, 3) else 3 if d[0] == 3 else 4


def wedge(s, o, d, x, y, cross):
    if not cross:
        return s.var("wedge_same", o, d, *sorted((x, y)))
    a, b, c = o
    return s.var("wedge_cross", *min((o, d, x, y), ((a, c, b), d[::-1], y, x)))


def wedge_edges(s):
    """Edge Gram of 1, t_i, t_j, z_ij and the corresponding class sums."""
    from joint_density import key, product, second, square

    z, w, f, u = (defaultdict(Form) for _ in range(4))
    labels = defaultdict(set)
    seen = set()
    for o, v in s.views.items():
        a, b, c = o
        for p in v.rows(1):
            if not p.edges:
                continue
            d, e = p.degree(), p.degree(1)
            label = group(e)
            labels[o, d].add(label)
            k = key(v, p)
            r, t, h = p.r, p.g[1][1], p.g[2][2]
            sq = square(v, p)
            fourth = s.var("wedge_fourth", k)
            t2 = s.var("wedge_second", o, d, e)
            left = v.energy[p.counts]
            z[o, d, label].add(sq, b)
            w[o, d, label].add(left, b)
            f[o, d, label].add(fourth, b)
            u[o, d].add(t2, b)
            if k in seen:
                continue
            seen.add(k)
            h2 = s.var("wedge_second", (b, a, c), e, d)
            th = product(v, p)
            right = s.views[b, a, c].energy[p.renamed(True, False).counts]
            s.blocks.append(
                [[r, t, h, sq], [t, t2, th, left], [h, th, h2, right], [sq, left, right, fourth]]
            )
            s.pos.extend((10 * t - 9 * t2, 10 * h - 9 * h2, sq - fourth))
        for d in sorted({p.degree() for p in v.rows(0)}):
            s.eq.append(u[o, d] - d[0] * second(v, d))
    return z, w, f, {k: sorted(vals) for k, vals in labels.items()}


def wedge_roots(s, o, z, w, f, labels):
    """At each centre split B and C by the degrees of its neighbours."""
    from joint_density import second
    from joint_spectral import root

    a, b, c = o
    v = s.views[o]
    opp = (a, c, b)
    for d in sorted({p.degree() for p in v.rows(0)}):
        other = d[::-1]
        left, right = labels.get((o, d), ()), labels.get((opp, other), ())
        lead = (o, d) <= (opp, other)
        for cross in (False, True):
            if cross and not lead:
                continue
            target = root(s, o, d, "diag_mix" if cross else "diag")
            for x in left:
                for y in right if cross else left:
                    value = wedge(s, o, d, x, y, cross)
                    if cross or x <= y:
                        s.pos.append(value)
                    target = target - value
            s.eq.append(target)
        for x in left:
            s.pos.append(
                z[o, d, x]
                - total(wedge(s, o, d, x, y, False) for y in left)
                - total(wedge(s, o, d, x, y, True) for y in right)
            )
            s.pos.append(wedge(s, o, d, x, x, False) - f[o, d, x])
        if not lead:
            continue
        rows = list(v.rows(0, d))
        r = total(p.r for p in rows)
        t = total(p.g[1][1] for p in rows)
        H = second(v, d)
        keys = [(o, d, x) for x in left] + [(opp, other, y) for y in right]
        block = [[r, t] + [z[k] for k in keys], [t, H] + [w[k] for k in keys]]
        for i, k in enumerate(keys):
            u, e, x = k
            row = [z[k], w[k]]
            for j, (_, _, y) in enumerate(keys):
                cross = (i < len(left)) != (j < len(left))
                row.append(wedge(s, u, e, x, y, cross))
            block.append(row)
        s.blocks.append(block)


def wedge_endpoints(s, o, cross, f, labels):
    """Sum the path-wise Cauchy slack and, where valid, four-cycle cancellation."""
    from joint_spectral import pair

    a, b, c = o
    if cross and b > c:
        return
    endpoint_order = (b, c, a) if cross else (b, a, c)
    samples = b * (c if cross else b - 1)
    terms = defaultdict(list)
    plus, minus = defaultdict(Form), defaultdict(Form)
    for p in s.views[endpoint_order].rows(int(cross)):
        m = p.counts[1 + int(cross)][2]
        if not m:
            continue
        x, y = [group(p.degree(i)[::-1] if cross else p.degree(i)) for i in (0, 1)]
        if (not cross or b == c) and x > y:
            continue
        terms[x, y].append((m, pair(s, endpoint_order, p, "norm")))
        if not cross and b <= 10 and m >= 2:
            u, v = p.projections[0, 1, 3], p.projections[1, 1, 3]
            energy = p.g[u][u] + p.g[v][v]
            plus[x, y].add(energy + 2 * p.g[u][v])
            minus[x, y].add(energy - 2 * p.g[u][v])

    products = defaultdict(Form)
    for d in sorted({p.degree() for p in s.views[o].rows(0)}):
        left = labels.get((o, d), ())
        right = labels.get(((a, c, b), d[::-1]), ()) if cross else left
        for x in left:
            for y in right:
                if (not cross or b == c) and x > y:
                    continue
                products[x, y].add(wedge(s, o, d, x, y, cross), a)
                if not cross and x == y:
                    products[x, y].add(f[o, d, x], -a)
    for key in sorted(terms.keys() | products.keys()):
        den = lcm(*(m for m, _ in terms[key]))
        expr = den * products[key] - samples * total((den // m) * t for m, t in terms[key])
        if den == 1:
            s.eq.append(expr)
        else:
            s.pos.append(expr)
        if key in plus:
            # Twice sum D. All m=1 terms vanish, and m=0 terms are absent.
            diff = 2 * (products[key] - samples * total(t for _, t in terms[key]))
            for sign in (plus, minus):
                s.pos.append(9 * samples * sign[key] - 10 * (11 - b) * diff)


def wedges(s):
    z, w, f, labels = wedge_edges(s)
    for o in s.views:
        wedge_roots(s, o, z, w, f, labels)
        for cross in (False, True):
            wedge_endpoints(s, o, cross, f, labels)


def apply(s):
    swapped(s)
    pathcov(s)
    wedges(s)
