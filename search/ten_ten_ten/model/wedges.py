"""Apply after coupled.apply(). All auxiliary variables use 'four' and have magnitude <= 1."""

from collections import defaultdict
from math import lcm

from coupled import pair_names
from model import Form, total


def name(d, mode):
    # d[0] points towards the centre of the wedge.
    if mode == "flat":
        return 0
    if mode == "side":
        return min(d[0], 4)
    if mode == "full":
        return d
    if d[0] <= 2:
        return 0
    if d[1] <= 2:
        return 1
    return 2 if d == (3, 3) else 3 if d[0] == 3 else 4


def matrix(s, d, a, b, cross):
    if not cross:
        return s.var("four", "intra", d, *sorted((a, b)))
    return s.var("four", "inter", *min((d, a, b), (d[::-1], b, a)))


def apply(s, mode="five", edge=True):
    """Norm of each two-step product <= number of routes times sum of route norms."""
    deg = sorted({p.degree() for p in s.rows(0)})
    labels = sorted({name(d, mode) for d in deg})
    z, w, f, h = (defaultdict(Form) for _ in range(4))
    for p in s.rows(1):
        if not p.edges:
            continue
        d, e = p.degree(), p.degree(1)
        key = tuple(sorted((d, e)))
        b = name(e, mode)
        square = s.var("d19", "square", key)
        fourth = s.var("four", "edge4", key)
        z[d, b].add(square, 10)
        w[d, b].add(s.energy[p.counts], 10)
        f[d, b].add(fourth, 10)
        if edge:
            u = 2 * s.var("four", "edge2", d, e)
            h[d].add(u, 10)
        if d > e:
            continue
        if edge:
            v = 2 * s.var("four", "edge2", e, d)
            a, b = p.g[1][1], p.g[2][2]
            k = 2 * s.var("d19", "half_product", key)
            x, y = s.energy[p.counts], s.energy[p.renamed(True, False).counts]
            s.blocks.append(
                [[p.r, a, b, square], [a, u, k, x], [b, k, v, y], [square, x, y, fourth]]
            )
            s.pos.extend([10 * a - 9 * u, 10 * b - 9 * v])
        else:
            s.blocks.append([[p.r, square], [square, fourth]])
        s.pos.append(square - fourth)
    defaultdict(Form)
    for d in deg:
        e = d[::-1]
        A = {i: [a for a in labels if z[i, a]] for i in [d, e]}
        H = 2 * s.var("d19", "half_second", min(d, e))
        if edge:
            s.eq.append(h[d] - d[0] * H)
        for cross in (False, True):
            other = e if cross else d
            if cross and d > e:
                continue
            g = s.var("four", "diag_mix", d) if cross else s.var("four", "diag", d)
            for a in A[d]:
                for b in A[other]:
                    x = matrix(s, d, a, b, cross)
                    if cross or a <= b:
                        s.pos.append(x)
                    g = g - x
            s.eq.append(g)
        for a in A[d]:
            # Sum of both projection energies at the centre never exceeds one.
            s.pos.append(
                z[d, a]
                - total(matrix(s, d, a, b, False) for b in A[d])
                - total(matrix(s, d, a, b, True) for b in A[e])
            )
            s.pos.append(matrix(s, d, a, a, False) - f[d, a])
        if d > e:
            continue
        # Gram of 1,t_centre and grouped sums of squared overlaps on each side.
        rows = list(s.rows(0, d))
        r = total(p.r for p in rows)
        t = total(p.g[1][1] for p in rows)
        L = [(u, a, i) for i, u in enumerate([d, e]) for a in A[u]]
        block = [[r, t] + [z[u, a] for u, a, _ in L], [t, H] + [w[u, a] for u, a, _ in L]]
        for u, a, i in L:
            block.append([z[u, a], w[u, a]] + [matrix(s, u, a, b, i != j) for v, b, j in L])
        s.blocks.append(block)
    for dest in (0, 1):
        bucket = defaultdict(list)
        for p in s.rows(dest):
            if p.edges:
                continue
            m = p.counts[1 + dest][2]
            if not m:
                continue
            a, b = [name(p.degree(i)[::-1] if dest else p.degree(i), mode) for i in (0, 1)]
            if a > b:
                continue
            label, flip = pair_names(p, dest)
            y = s.var("four", "norm", (dest, label), int(flip))
            bucket[a, b].append((m, y))
        for a in labels:
            for b in labels:
                if a > b:
                    continue
                sums = Form()
                for d in deg:
                    if z[d, a] and z[d[::-1] if dest else d, b]:
                        sums.add(matrix(s, d, a, b, dest))
                    if not dest and a == b:
                        sums.add(f[d, a], -1)
                terms = bucket[a, b]
                den = lcm(*(m for m, x in terms))
                expr = den * sums - (9 + dest) * total((den // m) * x for m, x in terms)
                if den == 1:
                    s.eq.append(expr)
                else:
                    s.pos.append(expr)
