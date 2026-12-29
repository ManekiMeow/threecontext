"""Deficit-weighted counts by terminal degree in one-context endpoint pairs."""

from collections import defaultdict

from unequal import Form


def matrix(s, o, *, common_only=False):
    """For z,w in B retain the classes meeting w and those meeting both."""
    a, b, c = o
    kinds = ("both",) if common_only else ("w", "both")
    rows = defaultdict(Form)

    def put(i, j, v, k):
        if k:
            rows[i, j].add(v, k)

    # I_h(z) is the degree indicator of z in B. Its norm uses b-1 choices of w.
    for p in s.views[b, a, c].rows(0):
        h = (2, p.degree(), "z")
        put(h, h, 10 * p.r - 9 * p.g[1][1], b * (b - 1))
    for side in (0, 1):
        # The terminal i is in A or C. Order its degrees towards B first.
        v = s.views[c, b, a] if side else s.views[o]
        size = v.context_sizes[0]
        for p in v.rows(1):
            d = p.degree()
            h = (2, p.degree(1)[::-1] if side else p.degree(1), "z")
            q = 10 * p.r - 9 * p.g[2][2]
            fac = size * b * (d[0] - int(bool(p.edges)))
            for x in kinds:
                if x == "both" and not p.edges:
                    continue
                i = side, d, x
                put(i, h, q, fac)
                # Same terminal in both factors.
                for y in kinds:
                    if y != "both" or p.edges:
                        put(i, (side, d, y), q, fac)

        # Distinct terminals i,j. Both see w, only some need see z.
        for other in range(side, 2):
            cross = int(side != other)
            source = s.views[a, c, b] if cross else v
            fac = size * (c if cross else size - 1)
            target = 1 + cross
            for p in source.rows(cross):
                n = p.counts[target][2]
                if not n:
                    continue
                d = p.degree()[::-1] if cross else p.degree()
                e = p.degree(1)[::-1] if cross else p.degree(1)
                u = p.cell(target, 3)
                common = 10 * n * p.r - 9 * p.g[u][u]
                if common_only:
                    put((side, d, "both"), (other, e, "both"), common, fac * (n - 1))
                    continue
                left, right = Form(common), Form(common)
                for mask, part in ((1, left), (2, right)):
                    k = p.counts[target][mask - 1]
                    if k:
                        j = p.cell(target, mask)
                        part.add(10 * k * p.r - 9 * p.g[j][j])
                choices = {
                    ("w", "w"): (10 * (b - 9)) * p.r,
                    ("both", "w"): left,
                    ("w", "both"): right,
                    ("both", "both"): common,
                }
                for (x, y), allowed in choices.items():
                    put((side, d, x), (other, e, y), n * allowed - common, fac)
    keys = sorted({i for pair in rows for i in pair})
    return keys, [[rows[min(i, j), max(i, j)] for j in keys] for i in keys]


def apply(s, *, common_only=False):
    """One block per distinct endpoint size, with no new variables."""
    for o in s.views:
        if o[0] <= o[2]:
            _, block = matrix(s, o, common_only=common_only)
            s.blocks.append(block)
