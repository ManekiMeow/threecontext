"""Gram matrices after removing both lists of every intermediate event.

Use after joint_swapped.swapped(s). See JOINT_RESIDUAL.md.
"""

from collections import defaultdict
from math import lcm

from joint_swapped import clip, swap_key
from unequal import Form


def matrix():
    return [[Form() for _ in range(5)] for _ in range(5)]


class Slice:
    """One side of the partition of B by membership in N_B(x)."""

    def __init__(self):
        self.gram = matrix()
        self.trace_c = Form()
        self.covered = Form()
        self.covered_floor = Form()
        self.lower = [Form(), Form()]

    def rows(self, p, inside, b):
        S = p.neighbours(1)
        lead = [[0], S, p.neighbours(2), [1]]
        k = p.degree()[0]
        if not inside:
            k = b - k
        g = self.gram
        for i, col in enumerate(lead, 1):
            t = p.inner(S, col)
            g[0][i].add(t if inside else p.inner([0], col) - t)
            for j in range(i, 5):
                g[i][j].add(p.inner(col, lead[j - 1]), k)
        g[0][0].add(p.inner(S, S) if inside else p.g[0][0] - p.inner(S, S))

    def partner(self, M, h, side, inside, den, factor):
        """M is the Gram of coefficients of the four fixed columns at y."""
        if not h:
            return
        g = self.gram
        for i in range(4):
            t = M[1][i] if inside else M[0][i] - M[1][i]
            g[0][i + 1].add(t, -factor)
            for j in range(i, 4):
                g[i + 1][j + 1].add(M[i][j], -h * factor)
        q = M[1][1] if inside else M[0][0] - 2 * M[0][1] + M[1][1]
        self.lower[side].add(q, factor * (den // h))


def known(s, *name):
    return Form({s.ids[name]: 1})


def order(s, o, exact):
    a, b, c = o
    v = s.views[o]
    w = s.views[a, c, b]
    den = lcm(*range(1, b + 1))
    by = defaultdict(Slice)
    table = defaultdict(lambda: [Form() for _ in range(5)])
    for p in v.rows(0):
        d = clip(p.degree())
        for inside in (True, False):
            by[d, inside].rows(p, inside, b)
        # Diagonal y=x. This term belongs only to N_B(x).
        mass = p.g[1][1]
        by[d, True].partner([[mass] * 4] * 4, p.degree()[0], 0, True, den, 1)
        # Replace the diagonal Cauchy bound by the exact reverse edge energy below.
        by[d, True].lower[0].add(mass, -(den // p.degree()[0]))
        t = table[0, swap_key(p, 0)]
        t[0].add(p.g[2][2])
        t[1].add(p.inner([2], p.neighbours(1)))
        t[2].add(p.inner([2], p.neighbours(2)))
    for p in w.rows(1):
        # The C partner with common B neighbours. Use order A,C,B.
        t = table[1, swap_key(p, 1)]
        t[0].add(p.g[2][2])
        t[1].add(p.inner([2], p.neighbours(2)))
        if p.edges:
            t[2].add(p.g[2][2])
            t[3].add(p.g[1][2])
            t[4].add(w.energy[p.counts])
            # C neighbours of x only see B outside N_B(x).
            by[clip(p.degree()[::-1]), False].covered_floor.add(
                p.g[2][2], c * (den // p.degree(1)[1])
            )
    for (side, key), t in table.items():
        degree, counts, d = key
        h = counts[0]
        k = degree[side]
        if side:
            norm = known(s, "swap", (a, c, b), 1, key, "norm") if h else Form()
            mix = Form()
            norm2 = t[2]
            d = d[::-1]
        else:
            norm = known(s, "swap", o, 0, key, "norm") if h else Form()
            flip = ((a, c, b), (degree[::-1], counts[::-1], d[::-1]))
            norm2 = (
                known(s, "swap", flip[0], 0, flip[1], "norm") if counts[1] else Form()
            )
            order0, label = min((o, key), flip)
            mix = known(s, "swap", order0, 0, label, "mix") if min(counts) else Form()
        M = [
            t[:4],
            [t[1], norm, mix, Form()],
            [t[2], mix, norm2, t[3]],
            [t[3], Form(), t[3], t[4]],
        ]
        for inside in (True, False):
            by[d, inside].partner(
                M, h if inside else k - h, side, inside, den, c if side else a - 1
            )
    for p in v.rows(1):
        # Exact C trace from the projection of b onto C.
        k = p.proj(1, 2)
        u = by[clip(p.degree()), bool(p.edges)]
        u.trace_c.add(p.inner(k, k), b)
        if (2, 3) in p.cells:
            i = p.projections[1, 2, 3]
            u.covered.add(p.g[i][i], b)
    other = s.views[b, a, c]
    for p in other.rows(1):
        if p.edges:
            by[clip(p.degree(1)), True].lower[0].add(other.energy[p.counts], b * den)
    blocks = {}
    for inside in (True, False):
        balance = Form()
        for d, tag in sorted(by):
            if tag != inside:
                continue
            u = by[d, tag]
            g = u.gram
            excess = den * u.covered - u.covered_floor
            if not inside:
                s.pos.append(excess)
            s.pos.append(den * u.trace_c - u.lower[1] - excess)
            if exact:
                trace_a = s.var("residual", o, d, tag)
                balance.add(trace_a)
                s.pos.append(den * trace_a - u.lower[0])
                g[0][0].add(trace_a, -1)
            g[0][0].add(u.trace_c, -1)
            if not exact:
                g[0][0] = den * g[0][0] - u.lower[0]
                for i in range(5):
                    for j in range(max(i, 1), 5):
                        g[i][j] = den * g[i][j]
            n = 4 if inside else 5
            m = [[g[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]
            blocks[o, d, tag] = m
            s.blocks.append(m)
        if exact:
            for p in other.rows(1):
                if p.edges:
                    n = p.degree()[0]
                    balance.add(other.energy[p.counts], -b * (n if inside else a - n))
            s.eq.append(balance)
    return blocks


def apply(s, *, exact=True):
    """Add the residual Grams for every physical context order."""
    result = {}
    for o in s.views:
        result.update(order(s, o, exact))
    return result
