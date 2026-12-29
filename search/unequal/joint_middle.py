"""Common-neighbor capacities and vector identities with named sizes."""

from collections import defaultdict

from unequal import total


def capacity(s, o, d):
    a, b, c = o
    v = s.views[o]
    # Given i in A and z in B adjacent to i, count partners j in A or C sharing z.
    for dest in (0, 1):
        right = s.views[a, c, b].rows(1, d[::-1]) if dest else v.rows(0, d)
        groups = defaultdict(list)
        for p in v.rows(1, d):
            if not p.edges:
                continue
            k, l = p.degree(1)
            cost = l if dest else k - 1
            if cost:
                vals = p.r, p.g[1][1], p.g[2][2], p.g[1][2], v.energy[p.counts]
                groups[k if dest else l].append([b * cost * x for x in vals])
        if not groups:
            continue
        pay = defaultdict(list)
        for p in right:
            side = 1 + dest
            m = p.counts[side][2]
            if not m:
                continue
            bound = a - p.degree(1)[0] if dest else c - sum(p.counts[2])
            j = p.cell(side, 3)
            u = p.projections[0, side, 3]
            vals = m * p.r, m * p.g[1][1], p.g[j][j], p.g[1][j], p.g[u][u]
            pay[bound].append([(c if dest else a - 1) * x for x in vals])
        for threshold in sorted(pay):
            if threshold >= max(groups):
                continue
            pos = [r for k, entries in groups.items() if k <= threshold for r in entries]
            neg = [r for k, entries in pay.items() if k <= threshold for r in entries]
            r, t, w, x, e = (total(v[i] for v in pos) - total(v[i] for v in neg) for i in range(5))
            s.pos.extend([r, 10 * r - 9 * t, 10 * r - 9 * w, t - e])
            s.blocks.append([[w, x], [x, e]])


def fan(s, o, d):
    a, b, c = o
    same = list(s.views[o].rows(0, d))
    cross = list(s.views[o].rows(1, d))
    reverse = list(s.views[a, c, b].rows(1, d[::-1]))

    def neighbours(p, side):
        idx = [3 + j for j, (k, m) in enumerate(p.cells) if k == side and m & 2]
        if p.edges and side == 0:
            idx.append(1)
        return idx

    def dot(p, k, idx):
        lead = [p.neighbours(1), p.neighbours(2), p.proj(0, 2)][k]
        return p.inner(lead, idx)

    def tot(rows, k, q):
        return total(p.degree(1)[q] * dot(p, k, [2]) for p in rows)

    for k in (1, 2):
        yield (a - 1) * total(dot(p, k, neighbours(p, 1)) for p in same) - b * tot(cross, k, 0)
    for k in (0, 1, 2):
        diag = total(dot(p, k, [1]) for p in same)
        yield (
            b * total(dot(p, k, neighbours(p, 0)) for p in cross)
            - (a - 1) * tot(same, k, 0)
            - d[0] * diag
        )
    yield b * total(dot(p, 0, neighbours(p, 2)) for p in cross) - c * tot(reverse, 1, 1)
    yield total(b * dot(p, 0, p.proj(1, 2)) - dot(p, 0, [0]) for p in cross)


def apply(s):
    for o, v in s.views.items():
        for d in sorted({p.degree() for p in v.rows(0)}):
            capacity(s, o, d)
            s.eq.extend(fan(s, o, d))
