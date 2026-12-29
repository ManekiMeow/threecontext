"""Conditional edge counts, common-neighbour capacities and rectangle counts."""

from collections import defaultdict

from model import Form, total


def counts(s):
    for d in sorted({p.degree() for p in s.rows(0)}):
        A = list(s.rows(0, d))
        B = list(s.rows(1, d))
        C = list(s.rows(1, d[::-1]))
        for f in (lambda p: p.r, lambda p: p.g[1][1]):

            def count(rows, j, f=f):
                return total(p.degree(1)[j] * f(p) for p in rows)

            q = total(f(p) for p in A)
            s.eq.append(9 * count(A, 0) + d[0] * q - 10 * count(B, 0))
            if d[0] < d[1]:
                s.eq.append(count(B, 1) - count(C, 1))
            s.pos.append(10 * count(B, 0) - 28 * q)
            s.pos.append(10 * count(B, 1) - 28 * q)
            # 3.22e
            s.pos.append(
                (int(d[0] >= 4) - 1) * q
                + 9 * total(f(p) for p in A if p.degree(1)[0] >= 4)
                + 10 * total(f(p) for p in B if p.degree(1)[0] >= 4)
            )
            s.pos.append(
                10 * total(f(p) for family in (B, C) for p in family if p.degree(1)[1] >= 4) - q
            )

            # Mark f counts singles and sevens in the whole graph.
            def special(t):
                return min(t) == 1 or max(t) == 7

            cost = 9 * total(f(p) for p in A if special(p.degree(1)))
            for family in (B, C):
                cost.add(total(f(p) for p in family if special(p.degree(1))), 10)
            s.pos.append((1 - int(special(d))) * q - cost)


def capacity(s):
    for d in sorted({p.degree() for p in s.rows(0)}):
        for dest in [0, 1]:
            # i in A, z in B, j in A or C. If j in C, swap B and C to read tables.
            left = list(s.rows(1, d))
            right = list(s.rows(dest, d[::-1] if dest else d))
            groups = defaultdict(list)
            for p in left:
                if not p.edges:
                    continue
                k, l = p.degree(1)
                cost = l if dest else k - 1
                if not cost:
                    continue
                vals = p.r, p.g[1][1], p.g[2][2], p.g[1][2], s.energy[p.counts]
                groups[k if dest else l].append([10 * cost * x for x in vals])
            if not groups:
                continue
            pay = defaultdict(list)
            for p in right:
                a = 1 + dest
                m = p.counts[a][2]
                if not m:
                    continue
                cap = 10 - (p.degree(1)[0] if dest else sum(p.counts[2]))
                j = p.cell(a, 3)
                u = p.projections[0, a, 3]
                vals = m * p.r, m * p.g[1][1], p.g[j][j], p.g[1][j], p.g[u][u]
                pay[cap].append([(9 + dest) * x for x in vals])
            if not pay:
                continue
            for b in sorted(pay):
                if b >= max(groups):
                    continue
                rows = [v for k, ls in groups.items() if k <= b for v in ls]
                costs = [v for k, ls in pay.items() if k <= b for v in ls]
                f = [total(v[i] for v in rows) - total(v[i] for v in costs) for i in range(5)]
                r, t, w, x, e = f
                s.pos.extend([r, 10 * r - 9 * t, 10 * r - 9 * w, t - e])
                s.blocks.append([[w, x], [x, e]])


def anchor(s):
    assert s.bucket(0, 2) != s.bucket(0, 3)
    sums = defaultdict(lambda: [Form() for _ in range(5)])
    use = [p for p in s.rows(0) if p.counts[1][2]]
    for p in use:
        n = p.counts
        parts = s.split_rows.get((0, n), {})
        if 2 not in parts:
            continue
        v = parts[2]
        t, x, y = v[2], v[3], v[5]
        h = 10 - sum(n[2])
        for a, b in zip(sums[p.degree(), h], v[:5]):
            a.add(b, 9)
        s.eq.extend([x + y - t, v[4] + v[6] - x, v[6] + v[7] - y])
        # Each pair can be the neighbourhood of at most one row.
        s.pos.append(p.r - v[0])
        for k, r in [(1, v[1]), (2, v[8])]:
            s.mass(p.g[k][k] - r, p.r - v[0])
        # Every other common neighbour is comparable with this one.
        j = p.cell(1, 3)
        mass = p.g[j][j] - t
        if n[1][2] > 1:
            # conditional deficits: 9(t_i+t_u)<=16 on the scale 10*p
            # Check formula: remaining nA - 1 when present, nA when absent. On absence total nA*10/9.
            s.pos.append(
                (n[1][2] - 1) * (16 * v[0] - 9 * t) + 10 * n[1][2] * (p.r - v[0]) - 9 * mass
            )
    for p in s.rows(1):
        if not p.edges or p.degree()[0] != 2:
            continue
        k = p.degree(1)
        vals = p.r, p.g[2][2], p.g[1][1], p.g[1][2], s.energy[p.renamed(True, False).counts]
        for a, b in zip(sums[k, p.degree()[1]], vals):
            a.add(b, -10)
    s.eq.extend(f for fs in sums.values() for f in fs if any(f.values()))


def rectangles(s, private=True):
    # i ~ z,w, j may see both or just one of z,w. Retain k=degree(i towards w).
    # If i,j in different contexts, z,w are in remaining context. Conversely.
    buck = s.bucket if hasattr(s, "bucket") else lambda typ, x: x
    for lr, rr in ((0, 0), (0, 1), (1, 0)):
        rows = defaultdict(lambda: [Form() for _ in range(6)])
        for p in s.rows(lr):
            a = 1 + lr
            b = a + rr
            k = buck(rr, p.degree()[b - 1])
            for z, w in ((3, 3), (1, 3), (3, 1)) if private else ((3, 3),):
                dz = p.counts[a][z - 1]
                dw = p.counts[b][w - 1]
                if not dw or not dz:
                    continue
                delta = int(a == b and z == w)
                if dw == delta:
                    continue
                u, v = p.cell(a, z), p.cell(b, w)
                vals = (
                    dz * (dw - delta) * p.r,
                    dz * (dw - delta) * p.g[1][1],
                    (dw - delta) * p.g[u][u],
                    (dw - delta) * p.g[1][u],
                    (dz - delta) * p.g[v][v],
                    (dz - delta) * p.g[1][v],
                )
                for f, h in zip(rows[k, z, w], vals):
                    f.add(h, 9 + lr)
        for (dest, n), parts in s.split_rows.items():
            if dest != rr:
                continue
            for z, w in ((3, 3), (1, 3), (3, 1)) if private else ((3, 3),):
                mask = (z == 3) + 2 * (w == 3)
                # Reversed roots z,w, i in first common cell, j in the same or other target.
                m = n[1 + dest + lr][mask - 1] - int(not lr and mask == 3)
                if not m:
                    continue
                for k, v in parts.items():
                    for f, u in zip(rows[k, z, w], (0, 2, 1, 3, 8, 5)):
                        f.add(v[u], -m * (9 + rr))
        s.eq.extend(f for fs in rows.values() for f in fs if any(f.values()))
