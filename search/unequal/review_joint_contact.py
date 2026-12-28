"""Covariances of projected neighbor sums against the marked partner.

Call after covariance, incidence and full quotient. See JOINT_REVIEW_CONTACT.md.
"""

from joint_spectral import degrees, reversed_root, root
from review_joint_centered import cross_rows, same
from unequal import Form, total


def diagonal(s, o, d):
    q = 10 * root(s, *reversed_root(o, d), "w")
    t = 10 * root(s, o, d, "t")
    r = root(s, o, d, "second")
    return [[q - r, q - 3 * r], [q - 3 * r, t - 9 * r]]


def within(s, o, p):
    H = same(s, o, p)
    C = ((0, 0, 1), (-1, 2, 2))
    return [
        [
            total(x * y * H[i][3 + j] for i, x in enumerate(u) if x for j, y in enumerate(v) if y)
            for v in C
        ]
        for u in C
    ]


def matrix(s, o):
    """Use one column pair per class in A and B. The label is an event of B."""
    a, b, c = o
    rev = b, a, c
    groups = {z: degrees(s.views[z]) for z in (o, rev)}
    classes = [(k, d) for k, z in enumerate((o, rev)) for d in groups[z]]
    n = 2 * len(classes)
    M = [[Form() for _ in range(n)] for _ in range(n)]

    def add(i, j, w, H):
        r = 2 * classes.index(i)
        t = 2 * classes.index(j)
        for u in range(2):
            for v in range(2):
                if r + u <= t + v:
                    M[r + u][t + v].add(H[u][v], w)

    for k, z in enumerate((o, rev)):
        for d in groups[z]:
            f = b - 1 if k else d[0] * (b - d[0])
            add((k, d), (k, d), f * z[0], diagonal(s, z, d))
        for p in s.views[z].rows(0):
            d, h = p.degree(), p.degree(1)
            if d > h:
                continue
            f = -1 if k else b * p.counts[1][2] - d[0] * h[0]
            if f:
                add((k, d), (k, h), f * z[0] * (z[0] - 1), within(s, z, p))
    for (tag, _, (d, h)), H in cross_rows(s, o, groups):
        scale = (b - d[0]) * a * b if tag == "edge" else -d[0]
        add((0, d), (1, h), scale, [row[2:] for row in H[:2]])
    for i in range(n):
        for j in range(i):
            M[i][j] = M[j][i]
    return classes, M


def apply(s):
    n = len(s.ids)
    for o in sorted(s.views):
        _, M = matrix(s, o)
        s.blocks.append(M)
    if n != len(s.ids):
        raise ValueError("Missing second moments, incidence or full quotient")
