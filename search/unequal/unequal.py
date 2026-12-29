"""Averaged two-root projection system for three named context sizes."""

import sys
from pathlib import Path
from itertools import permutations
from math import gcd

from profiles import cap, catalog, orders, sym

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "degree30"))
from model import System, Form, total, key
from projections import Projected


class Bank(System):
    rename_contexts = False

    def __init__(self, shape):
        self.context_sizes = shape
        self.aut = [p for p in permutations(range(3)) if tuple(shape[i] for i in p) == shape]
        super().__init__()

    def moment(self, c, edges, mark=()):
        rep = min(key(tuple(p[i] for i in c), edges, mark, False) for p in self.aut)
        return self.var("moment", *rep)

    def mass(self, x, r):
        self.pos.extend([x, 10 * r - 9 * x])

    def dedup(self):
        for kind in ["eq", "pos"]:
            out = {}
            for row in getattr(self, kind):
                pairs = sorted((i, x) for i, x in row.items() if x)
                if pairs:
                    den = gcd(*(x for _, x in pairs))
                    if pairs[0][1] < 0 and kind == "eq":
                        den = -den
                    sig = tuple((i, x // den) for i, x in pairs)
                    out[sig] = Form(sig)
            setattr(self, kind, list(out.values()))


class View(Projected):
    mass = Bank.mass

    def __init__(self, bank, o):
        self.context_sizes = o
        self.bank = bank
        self.order = next(
            p for p in permutations(range(3)) if tuple(bank.context_sizes[i] for i in p) == o
        )
        super().__init__()
        self.eq, self.pos, self.blocks = bank.eq, bank.pos, bank.blocks

    def var(self, *name):
        return self.bank.var(self.context_sizes, *name)

    def moment(self, c, edges, mark=()):
        return self.bank.moment(tuple(self.order[i] for i in c), edges, mark)

    def edge_totals(self, dest, d, mask):
        data = super().edge_totals(dest, d, mask)
        return {0: [total(t[i] for t in data.values()) for i in range(7)]}

    def split(self, vals, keys, label):
        yield 0, vals

    def limit(self, p, uniform):
        a, b, c = self.context_sizes
        if uniform:
            for i, root in enumerate(p.colours, 1):
                self.eq.append(self.context_sizes[root] * p.g[i][i] - 10 * p.r)
            for i, (side, mask) in enumerate(p.cells, 3):
                self.eq.append(
                    self.context_sizes[side] * p.g[i][i] - 10 * p.counts[side][mask - 1] * p.r
                )
        for i, targets in enumerate(((b, c), (a, c) if p.colours[1] else (b, c))):
            d = p.degree(i)
            x, y = p.g[i + 1][i + 1], p.g[2 - i][2 - i]
            num, den = cap(targets, d).as_integer_ratio()
            self.pos.append(num * p.r - den * x)
            if p.edges and d[0] == 1:
                self.pos.extend([10 * p.r - 4 * x - 9 * y, 128 * p.r - 125 * x - 99 * y])
        if not p.colours[1]:
            y, z = p.counts[1:]
            if not (y[0] * z[1] or y[1] * z[0]):
                self.pos.append(10 * p.r - 9 * p.g[1][1] - 9 * p.g[2][2])
        if not p.colours[1] and any(not min(z[:2]) for z in p.counts[1:]):
            self.pos.append(16 * p.r - 9 * p.g[1][1] - 9 * p.g[2][2])

    def star(self, d, other):
        a, b, c = self.context_sizes
        own = list(self.rows(0, d))
        cross = list(self.rows(1, d))
        rev = list(other.rows(1, d[::-1]))
        self.pos.append(
            total(10 * p.r - 9 * p.g[1][1] for p in own)
            - (a - 1) * total(p.g[2][2] for p in own if not any(n[2] for n in p.counts))
        )
        for weighted in (False, True):

            def w(p):
                return p.g[1][1] if weighted else p.r

            self.eq.append(
                total((d[0] + (a - 1) * p.degree(1)[0]) * w(p) for p in own)
                - b * total(p.degree(1)[0] * w(p) for p in cross)
            )
            self.eq.append(
                b * total(p.degree(1)[1] * w(p) for p in cross)
                - c * total(p.degree(1)[1] * w(p) for p in rev)
            )
            for n, rows in ((b, cross), (c, rev)):
                self.pos.append(
                    ((n - 9) * 25 // 16) * total(w(p) for p in own)
                    - n * total(w(p) for p in rows if 1 in p.degree(1))
                )
            self.pos.append(
                (((a - 9) * 25 // 16) - int(1 in d)) * total(w(p) for p in own)
                - (a - 1) * total(w(p) for p in own if 1 in p.degree(1))
            )

    def grouped(self, d):
        super().grouped(d)
        for dest in (0, 1):
            g = self.blocks[dest - 2]
            cols = {}
            for i, p in enumerate(self.rows(dest, d)):
                name = p.edges, tuple(a[2] for a in p.counts)
                cols.setdefault(name, []).append(i + 6)
            groups = [[i] for i in range(1, 6)] + list(cols.values())
            self.blocks[dest - 2] = [
                [total(g[i][j] for i in row for j in col) for col in groups] for row in groups
            ]

    def assemble(self, views):
        a, b, c = self.context_sizes
        degrees = sorted({p.degree() for p in self.pairs.values()})
        for dest, edge in ((1, True), (1, False), (0, False)):
            table = {
                p.counts: (p.r, p.g, p.cells) for p in self.rows(dest) if bool(p.edges) == edge
            }
            self.match((0, dest), ((0, 1),) if edge else (), table)
        swapped = {}
        for d in degrees:
            self.grouped(d)
            self.sum_projections(d)
            for dest, side in ((0, 1), (0, 2), (1, 2)):
                for mask in (1, 3):
                    self.through_cell(dest, side, d, mask, swapped, views[a, c, b])
        leaves = total(p.r for p in self.rows(0) if 1 in p.degree())
        self.pos.append(((a - 9) * 25 // 16) * self.one - a * leaves)


def build(shape, records=None, uniform=False, twice=False, star=False):
    if records is None:
        records = catalog(shape)
    s = Bank(shape)
    s.exchange()
    views = {o: View(s, o) for o in orders(shape)}
    for entry in sorted(records):
        o, dest, edge, n = entry
        c = (0, dest)
        edges = ((0, 1),) if edge else ()
        v = views[o]
        if (c, edges, n) in v.pairs:
            continue
        p = v.pair_block(c, edges, n)
        v.limit(p, uniform)
        for k, flip, swap in sym(*entry):
            new = views[k[0]]
            q = p.renamed(flip, swap)
            label = c, edges, q.counts
            if label in new.pairs:
                new.identify(new.pairs[label], q)
            else:
                new.pairs[label] = q
    for v in views.values():
        v.edge_energies()
    for v in views.values():
        v.assemble(views)
    if twice:
        import twice as extra

        for (a, b, c), v in views.items():
            extra.apply(v, views[a, c, b])
    if star:
        for (a, b, c), v in views.items():
            for d in sorted({p.degree() for p in v.pairs.values()}):
                v.star(d, views[a, c, b])
    s.dedup()
    s.views = views
    return s
