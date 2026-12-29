"""Count ordered pairs of paths through B with one squared amplitude.

Use after joint_swapped.swapped(s). See JOINT_SCATTER.md.
"""

from collections import defaultdict
from itertools import combinations
from math import lcm

from joint_density import key as edge_key
from joint_swapped import clip, swap_key
from unequal import Form, total


def known(s, *name):
    return Form({s.ids[name]: 1})


class Cell:
    def __init__(self):
        self.r = Form()
        self.t = Form()
        self.w = Form()
        self.mass = Form()
        self.norm = Form()

    def add(self, p, dest, hit):
        side = 1 + dest
        mask = 3 if hit else 2
        self.r.add(p.r)
        self.t.add(p.g[2][2])
        ix = p.projections[1, side, mask]
        self.w.add(p.g[ix][ix])
        self.mass.add(p.g[p.cell(side, mask)][p.cell(side, mask)])
        if not hit:
            self.norm.add(p.g[2][2] - 2 * p.inner([2], p.neighbours(side)))

    def finish(self, s, o, dest, key, hit, flow, z):
        a, b, c = o
        e, h, d = key
        self.n = h[0] if hit else e[dest] - h[0]
        self.d = d[::-1] if dest else d
        self.e = e
        self.other = h[1] if not dest else 0
        if h[0]:
            order = (a, c, b) if dest else o
            self.norm.add(known(s, "swap", order, dest, key, "norm"))
        self.upper = 9 * self.w + 10 * self.r - 9 * self.t
        self.lower = 9 * self.w - 10 * self.n * self.r + 9 * self.mass
        if flow:
            self.E = (
                self.norm
                if self.n == 1
                else s.var("scatter", o, dest, key, hit, "energy")
            )
            if self.n >= 2:
                s.pos.append(self.n * self.E - self.norm)
            if z:
                self.Z = s.var("scatter", o, dest, key, hit, "z")
                s.pos.extend(
                    [
                        10 * self.Z - 9 * self.E,
                        10 * self.Z - 9 * self.w,
                        10 * self.n * self.r - 9 * self.mass - 10 * self.Z + 9 * self.E,
                    ]
                )
            else:
                s.pos.append(9 * self.E - self.lower)


def collect(s, o, dest, flow, z):
    a, b, c = o
    v = s.views[a, c, b] if dest else s.views[o]
    out = defaultdict(dict)
    for p in v.rows(dest):
        if p.edges:
            continue
        row = out[swap_key(p, dest)]
        for hit, mask in ((True, 3), (False, 2)):
            if (1 + dest, mask) in p.cells:
                entry = row.setdefault(hit, Cell())
                entry.add(p, dest, hit)
    for key, row in out.items():
        for hit, t in row.items():
            t.finish(s, o, dest, key, hit, flow, z)
    return dict(out)


def margins(s, o, dest, hit, z):
    """E by y degree and (l-1)E summed over all, excluding x=y and x~y."""
    a, b, c = o
    j = c if dest else a
    v = s.views[b, j, a if dest else c]
    energy, squares = defaultdict(Form), defaultdict(Form)
    moment = Form()
    for p in v.rows(1):
        if not p.edges:
            continue
        e = p.degree(1)
        key = (0, e[0]) if dest else e
        d = p.degree()[dest]
        k = d - int(not dest) if hit else a - d - dest * e[1]
        q = v.energy[p.counts]
        energy[key].add(q, b * j * k)
        if z:
            squares[key].add(known(s, "joint", "square", edge_key(v, p)), b * j * k)
        if dest and not hit:
            moment.add(q, -b * j * (e[0] - 1) * e[1])
    for p in s.views[b, a, c].rows(0):
        if (1 + dest, 3) not in p.cells:
            continue
        u = p.projections[0, 1 + dest, 3]
        n = p.counts[1]
        k = n[2] - int(not dest) if hit else a - sum(n)
        moment.add(p.g[u][u], b * (b - 1) * k)
    return energy, squares, moment


def by_source(s, o, dest, hit):
    a, b, c = o
    out = defaultdict(Form)
    if dest:
        for p in s.views[o].rows(1):
            if bool(p.edges) != hit or (2, 2) not in p.cells:
                continue
            u = p.projections[1, 2, 2]
            out[clip(p.degree())].add(p.g[u][u], a * b)
    else:
        for d in sorted({clip(p.degree()) for p in s.views[o].rows(0)}):
            name = "residual", o, d, hit
            if name not in s.ids:
                return None
            out[d].add(known(s, *name), a)
        if hit:
            v = s.views[b, a, c]
            for p in v.rows(1):
                if p.edges:
                    out[clip(p.degree(1))].add(v.energy[p.counts], -a * b)
    return out


def other_moment(s, o, hit):
    """E weighted by the number of common C neighbours of two marks in A."""
    a, b, c = o
    g = Form()
    for p in s.views[b, c, a].rows(1):
        if (2, 3) not in p.cells:
            continue
        ix = p.projections[0, 2, 3]
        n = p.counts[2]
        k = n[2] - 1 if hit else n[1]
        g.add(p.g[ix][ix], b * c * k)
    return g


def bounds(s, o, dest, hit, cells, compact):
    """Eliminate E by optimizing a known weighted sum in each individual box."""
    a, _b, c = o
    samples = a * (c if dest else a - 1)
    energy, _, moment = margins(s, o, dest, hit, False)
    base = total(energy.values())
    dirs = [(1, 0)]
    cross = Form()
    if not dest:
        dirs.extend(((0, 1), (1, 1), (1, -1)))
        cross = other_moment(s, o, hit)
    den = 9 * lcm(*(t.n for t in cells))
    for u, v in dirs:
        lengths = sorted({u * t.n + v * t.other for t in cells if t.n > 1} or {0})
        for r in lengths:
            exact = den * (u * moment + v * cross + (u - r) * base)
            lo, hi = Form(), Form()
            for t in cells:
                factor = samples * (u * t.n + v * t.other - r)
                if factor == 0:
                    continue
                lower = (den // t.n) * t.norm
                upper = lower if t.n == 1 else (den // 9) * t.upper
                lo.add(lower if factor > 0 else upper, factor)
                hi.add(upper if factor > 0 else lower, factor)
            s.pos.extend([exact - lo, hi - exact])
    if not compact:
        for t in cells:
            s.pos.append(t.n * t.upper - 9 * t.norm)


def assign(s, o, dest, hit, cells, z):
    a, _b, c = o
    samples = a * (c if dest else a - 1)
    energy, squares, moment = margins(s, o, dest, hit, z)
    source = by_source(s, o, dest, hit)
    for t in cells:
        moment.add(t.E, -samples * (t.n - 1))
        energy[t.e].add(t.E, -samples)
        if z:
            squares[t.e].add(t.Z, -samples)
        if source is not None:
            source[t.d].add(t.E, -samples)
    s.eq.append(moment)
    if not dest:
        s.eq.append(
            other_moment(s, o, hit) - samples * total(t.other * t.E for t in cells)
        )
    s.eq.extend(energy.values())
    if source is not None:
        s.eq.extend(source.values())
    if z:
        s.eq.extend(squares.values())


def budgets(s, o, dest, table, z):
    a, b, c = o
    for key, row in table[o, dest].items():
        group = list(row.values())
        if not dest:
            e, h, d = key
            flip = (a, c, b), (e[::-1], h[::-1], d[::-1])
            if (o, key) > flip:
                continue
            group.extend(table[flip[0], 0][flip[1]].values())
        t = group[0]
        budget = 10 * t.r - 9 * t.t
        if z:
            s.pos.append(budget - total(10 * f.Z - 9 * f.w for f in group))
        else:
            for n in range(1, len(group) + 1):
                for sub in combinations(group, n):
                    s.pos.append(budget - 9 * total(f.E - f.w for f in sub))


def apply(s, *, flow=False, z=False, compact=False):
    """Use flow=True for exact energy matching. z=True also needs edge squares."""
    if z and not flow:
        raise ValueError("z=True needs flow=True")
    table = {
        (o, dest): collect(s, o, dest, flow, z) for o in s.views for dest in (0, 1)
    }
    for (o, dest), matrix in table.items():
        for hit in (True, False):
            cells = [row[hit] for row in matrix.values() if hit in row]
            if flow:
                assign(s, o, dest, hit, cells, z)
            else:
                bounds(s, o, dest, hit, cells, compact)
        if flow:
            budgets(s, o, dest, table, z)
    return table
