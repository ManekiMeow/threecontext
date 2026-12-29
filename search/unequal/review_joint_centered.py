"""Centered pair Grams using the second moments on each marked profile.

Call after joint_covariance, joint_incidence and full joint_quotient.
All entries are exact integer forms. See JOINT_REVIEW_CENTERED.md.
"""

from collections import defaultdict

from joint_covariance import moment
from joint_density import key
from joint_quotient import cross
from joint_spectral import degrees, pair
from unequal import Form, total


def same(s, o, p):
    """E f_i, E B f_i, E C f_i and the three corresponding columns at j."""
    cols = [[i + 1] if not h else p.proj(i, h) for i in range(2) for h in range(3)]
    masses = [moment(s, o, p), pair(s, o, p, "product"), moment(s, o, p, True)]
    return [
        [10 * p.inner(x, y) - masses[i // 3 + j // 3] for j, y in enumerate(cols)]
        for i, x in enumerate(cols)
    ]


def defect(G):
    """Compress the six projected columns to S f_i, S f_j."""
    x = (-1, 2, 2)
    return [
        [
            total(u * v * G[3 * i + a][3 * j + b] for a, u in enumerate(x) for b, v in enumerate(x))
            for j in range(2)
        ]
        for i in range(2)
    ]


def cross_base(s, o, p):
    """Four columns E C f_i, S f_i, E C f_j, S f_j, omitting the three mixed products."""

    def diag(i):
        c = p.proj(i, 2)
        q = 10 * p.inner(c, c)
        r = moment(s, o, p, bool(i))
        return q - r, q - 3 * r, 10 * p.g[1 + i][1 + i] - 9 * r

    a, b, c = diag(0)
    d, e, f = diag(1)
    r = pair(s, o, p, "product")
    w = 10 * p.inner([2], p.proj(0, 2)) - r
    h = 3 * r - 30 * p.g[1][2]
    return [[a, b, w, w], [b, c, w, h], [w, w, d, e], [w, h, e, f]]


def complete(block, mixed):
    """Restore the AB, AC, CB products after centering."""
    a, b, c = mixed
    # Some entries of the base block share the same Form.
    for i, j, x in ((0, 3, 2 * b), (1, 2, 2 * c), (1, 3, 4 * (a + b + c))):
        block[i][j] = block[j][i] = block[i][j] + x


def cross_rows(s, o, groups):
    """Single edge profiles and sums over nonedges with fixed ordered degrees."""
    a, b, _c = o
    scale = a * b
    mixed = cross(s, "full", o, groups)
    edges = {}
    missing = defaultdict(lambda: [[Form() for _ in range(4)] for _ in range(4)])
    for p in s.views[o].rows(1):
        d, h = p.degree(), p.degree(1)
        M = cross_base(s, o, p)
        if p.edges:
            y, r, u, v, z = s.incidence_edges[o, d, h][1]
            edge = edges[d, h] = (y - u - r, -1 * v - r, z - r)
            complete(M, edge)
            yield ("edge", o, (d, h)), M
        else:
            acc = missing[d, h]
            for i in range(4):
                for j in range(4):
                    acc[i][j].add(M[i][j], scale)
    for k, H in sorted(missing.items()):
        mix = mixed[k]
        if k in edges:
            mix = [x - scale * y for x, y in zip(mix, edges[k], strict=True)]
        complete(H, mix)
        yield ("missing", o, k), H


def rows(s, *, compact=False, cap=False):
    """Use compact=True to retain only the two defect columns."""
    groups = {o: degrees(v) for o, v in s.views.items()}
    for o, v in sorted(s.views.items()):
        a, b, _c = o
        for p in v.rows(0):
            if (o, 0, False, p.counts) != key(v, p):
                continue
            G = same(s, o, p)
            if compact or cap:
                H = defect(G)
            yield ("same", o, p.counts), H if compact else G
            if cap:
                yield (
                    ("cap", o, p.counts),
                    [[(a - 9) * G[3 * i][3 * j] - H[i][j] for j in range(2)] for i in range(2)],
                )
        if a > b:
            continue
        for k, M in cross_rows(s, o, groups):
            d, h = k[2]
            if a == b and d > h:
                continue
            if compact:
                M = [[M[i][j] for j in (1, 3)] for i in (1, 3)]
            yield k, M


def apply(s, *, compact=False, cap=False):
    n = len(s.ids)
    for _, M in rows(s, compact=compact, cap=cap):
        s.blocks.append(M)
    if n != len(s.ids):
        raise ValueError("Requires second moments, incidence and full quotient")
