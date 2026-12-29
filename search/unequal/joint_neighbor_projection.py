"""Join the class projections to the neighborhood sums without new variables."""

from collections import defaultdict
from itertools import combinations

import joint_neighbors as nb
from joint_quotient import clip, cross
from joint_spectral import degrees, reversed_root, root
from unequal import Form


def tests(shape):
    """Use one representative of each size multiset of targets."""
    used = set()
    for n in (1, 2):
        for targets in combinations(range(3), n):
            key = tuple(sorted(shape[x] for x in targets))
            if key not in used:
                used.add(key)
                yield targets


def tables(s, mode, threshold, quotient):
    shape = s.context_sizes

    def compress(i):
        if threshold is None:
            return i
        return i[0], tuple(int(v >= threshold) for v in i[1])

    def collapse(u):
        return None if u is None else (compress(u[0]), u[1])

    # Ordinary F and N vectors as in joint_neighbors, on scale 100.
    ordinary = defaultdict(Form)
    for (i, j), val in nb.table(s, mode).items():
        ordinary[collapse(i), collapse(j)].add(val, 10)

    # Mixed products with one projected class. For source labels x,y
    # only projections to a context other than x,y are present locally.
    mixed, projected = defaultdict(Form), defaultdict(Form)
    for x, a in enumerate(shape):
        for y, b in enumerate(shape):
            dest = int(x != y)
            pi = nb.order(x, y)
            o = tuple(shape[k] for k in pi)
            v = s.views[o]
            mul = 10 * a * (b - 1 + dest)
            for p in v.rows(dest):
                i, j = (
                    compress(nb.index(pi, k, p.degree(l), mode))
                    for l, k in enumerate(p.colours)
                )
                if dest:
                    # <B f_i, f_j> = <f_i, f_j> when j belongs to B.
                    mixed[(i, y), (j, y)].add(p.g[1][2], mul)
                for target in range(1 + dest, 3):
                    left = p.proj(0, target)
                    row = (i, pi[target])
                    for k in range(3):
                        if k == dest:
                            right = [2]
                        else:
                            right = [
                                h + 3
                                for h, (side, mask) in enumerate(p.cells)
                                if side == k and mask & 2
                            ]
                            if p.edges and k == 0:
                                right.append(1)
                        mixed[row, (j, pi[k])].add(p.inner(left, right), mul)
                    if not dest:
                        # Both projections of same-source classes. The
                        # equal-event term vanishes by triangle freedom.
                        other = 3 - target
                        projected[row, (j, pi[other])].add(
                            p.inner(left, p.proj(1, other)), mul
                        )
            if dest:
                continue
            for d in degrees(v):
                i = compress(nb.index(pi, 0, d, mode))
                t = root(s, o, d, "t")
                for k, u in ((1, (o, d)), (2, reversed_root(o, d))):
                    label = (i, pi[k])
                    mixed[label, None].add(t, 10 * a)
                    mixed[label, label].add(t, 10 * a)
                    mixed[label, (i, x)].add(root(s, *u, "w"), 10 * a)
    if quotient:
        from joint_population import rows

        gram, _ = rows(s, mode)
        groups = {
            o: sorted({clip(mode, d) for d in degrees(v)}) for o, v in s.views.items()
        }
        for x, y in combinations(range(3), 2):
            pi = nb.order(x, y)
            z = pi[2]
            o = tuple(shape[h] for h in pi)
            for (d, h), values in cross(s, mode, o, groups).items():
                i, j = nb.index(pi, 0, d, mode), nb.index(pi, 1, h, mode)
                prod = gram[(i, 1), (j, 1)]
                for (u, w), val in zip(((y, x), (z, x), (y, z)), values):
                    left, right = (compress(i), u), (compress(j), w)
                    projected[left, right].add(val + prod)
                    projected[right, left].add(val + prod)
    return ordinary, mixed, projected


def apply(s, mode="full", *, quotient=False, threshold=None):
    """Add PSD blocks for class and neighborhood sums on physical labels.

    Optional quotient=True requires joint_quotient.apply(s, mode) first.
    threshold=4 coarsens each degree to the bit d>=4, for larger ranges.
    """
    old = len(s.ids)
    G, K, H = tables(s, mode, threshold, quotient)
    if len(s.ids) != old:
        raise ValueError(
            "Missing prior variables. Check quotient mode and degree grouping"
        )
    groups = sorted({i[0] for i, j in G if i is not None})
    keep = [u for x in range(3) for u in [t for t in groups if t[0] == x][:-1]]
    if not keep:
        return
    classes = [(u, u[0]) for u in keep]

    def proj(left, right):
        if left > right:
            return proj(right, left)
        if left[1] == right[1]:
            return K[left, (right[0], right[0][0])]
        assert left[0][0] == right[0][0] or quotient
        return H[left, right]

    for targets in tests(s.context_sizes):
        neighbors = [
            (u, y) for u in keep if u[0] not in targets for y in range(3) if y != u[0]
        ]
        projections = [
            (u, x)
            for u in keep
            if quotient or u[0] not in targets
            for x in targets
            if x != u[0]
        ]
        if not projections or not neighbors:
            continue
        base = [None] + classes + neighbors
        top = nb.matrix(G, base)
        block = [row + [K[v, u] for v in projections] for u, row in zip(base, top)]
        for v in projections:
            block.append([K[v, u] for u in base] + [proj(v, w) for w in projections])
        s.blocks.append(block)
