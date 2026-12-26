"""Incidence sums projected onto the first context or the third. Requires Projected.build()."""

from collections import defaultdict
from math import lcm

from model import Form


def label(p, dest, mode):
    d, h = p.degree(), p.degree(1)
    if mode == "exact":
        other = d
    elif mode == "medium":
        other = tuple(min(4, max(3, i)) for i in d)
    else:
        other = (0, 0)
    return (h if not dest else (0, h[1]), tuple(v[2] for v in p.counts[1 + dest :]), other)


def apply(s, mode="simple"):
    # u(X;j,k) = sum_{i in X, i~j} sqrt(t_i) G_ki. Group by k's degree,
    # use j,k in same context or j,k in the two different contexts outside X.
    A, B, C = -1 * s.one, -1 * s.one, Form()
    common = defaultdict(Form)
    private = defaultdict(Form)
    for p in s.rows(1):
        if p.edges:
            d, h = p.degree(), p.degree(1)
            g = s.energy[p.counts]
            A.add(g, 10 * d[0])
            C.add(g, 10 * d[1])
            for dest, k in enumerate([h, (0, h[0])]):
                common[dest, k].add(g, 10 * (d[dest] - int(not dest)))
                private[dest, k].add(g, 10 * (10 - d[dest]))
        else:
            B.add(p.inner([2], p.proj(0, 2)), 10 * p.counts[2][2])
    for p in s.rows(0):
        m = p.counts[1][2]
        A.add(p.inner([2], p.proj(0, 1)), 9 * m)
        C.add(p.inner([2], p.proj(0, 2)), 9 * m)
    den = lcm(*range(1, 8))
    # Compare sums of common and private cells to their individual term energies.
    for f in (common, private):
        for key in list(f):
            f[key] = den * f[key]
    zero = Form()
    for dest in (0, 1):
        freq = 9 + dest
        table = defaultdict(lambda: [Form() for _ in range(3)])
        for p in s.rows(dest):
            key = label(p, dest, mode)
            t, x, y = table[key]
            t.add(p.g[2][2])
            x.add(p.inner([2], p.neighbours(1 + dest)))
            if not dest:
                y.add(p.inner([2], p.neighbours(2)))

        def var(key, kind="norm", dest=dest):
            h, m, d = key
            if kind == "mix":
                key = min(key, (h[::-1], m[::-1], d[::-1]))
            return 10 * s.var("four", "swap", dest, key, kind)

        for key, (t, x, y) in table.items():
            h, c, d = key
            m = c[0]
            n = 0 if dest else c[1]
            k = h[dest]
            flip = (h[::-1], c[::-1], d[::-1])
            a = var(key) if m else zero
            b = var(flip) if n else zero
            g = var(key, "mix") if m and n else zero
            if dest or key <= flip:
                block = [[t, x, y], [x, a, g], [y, g, b]]
                ids = [i for i, v in enumerate([True, m, n]) if v]
                if len(ids) > 1:
                    s.blocks.append([[block[i][j] for j in ids] for i in ids])
            if m:
                common[dest, h].add(a, -freq * (den // m))
            if k > m:
                private[dest, h].add(t - 2 * x + a, -freq * (den // (k - m)))
            elif k == m:
                s.eq.append(a - t)
            if dest:
                C.add(a, -freq)
            else:
                A.add(a, -freq)
                B.add(g, -freq)
    s.eq.extend([A, B, C])
    s.pos.extend(common.values())
    s.pos.extend(private.values())
