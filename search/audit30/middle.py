"""Rebuild the remaining six families from the independently reconstructed pair atoms."""

from collections import defaultdict, Counter
from itertools import product, combinations_with_replacement
from math import comb, lcm
from base.rebuild import L, O, cap, total, sparse, ix
from pair_types import dual

FAMILY = {"elem", "swapped", "swapped_twice", "pathcov", "wedges", "fastcancel"}


class Check:
    def __init__(self, s, r):
        self.s, self.r = s, r
        self.v = r.var
        self.edges = [p for p in r.cross if p.edge]
        self.pair = {p.key: p for p in r.all}
        self.actual = defaultdict(Counter)
        self.expected = defaultdict(Counter)
        self.count = Counter()
        self.slots = Counter()
        for kind in ("pos", "eq", "blocks"):
            for j, (src, line) in enumerate(s.origins[kind]):
                mod = src.removesuffix(".py")
                if mod not in FAMILY or (mod == "fastcancel" and line != 55):
                    continue
                self.count[mod, kind] += 1
                row = getattr(s, kind)[j]
                if kind == "blocks":
                    self.slots[mod] += len(row) ** 2
                self.expected[mod, kind][self.canon(kind, row)] += 1

    def canon(self, kind, row):
        if kind == "blocks":
            return tuple(tuple(sparse(x) for x in line) for line in row)
        return sparse(row)

    def send(self, mod, kind, *rows):
        self.actual[mod, kind].update(self.canon(kind, r) for r in rows)

    def report(self):
        for mod in sorted(FAMILY):
            for kind in ("eq", "pos", "blocks"):
                a, b = self.expected[mod, kind], self.actual[mod, kind]
                if a != b:
                    missing, extra = a - b, b - a

                    def witness(m):
                        return str(min(m, key=lambda t: len(str(t)), default=None))[:240]

                    raise ValueError(
                        (
                            mod,
                            kind,
                            "missing",
                            missing.total(),
                            witness(missing),
                            "extra",
                            extra.total(),
                            witness(extra),
                        )
                    )
            print(mod, *[self.count[mod, t] for t in ("eq", "pos", "blocks")], self.slots[mod])
        print("Matched", self.count.total(), "conditions,", self.slots.total(), "matrix entries")

    def leaf(self):
        emit = lambda *rows: self.send("elem", "pos", *rows)
        # One representative per pair orbit in the wire dictionary.
        for k in self.s.ids:
            if not (isinstance(k[0], tuple) and k[1] == "r"):
                continue
            p = self.pair[k[0]]
            for d, x, y in [(p.d, p.t, p.v), (p.e, p.v, p.t)]:
                n, m = cap(d)
                if (n, m) != (10, 9):
                    emit(n * p.r - m * x)
                if p.edge and d[0] == 1:
                    emit(10 * p.r - 4 * x - 9 * y, 128 * p.r - 125 * x - 99 * y)
            if p.dest:
                continue
            if any(not a or not b for a, b, _ in p.n[1:]):
                emit(16 * p.r - 9 * (p.t + p.v))
            for a in (1, 2):
                count = p.n[a][2]
                if not count:
                    continue
                sites = 10 - sum(p.n[3 - a])
                exempt = 2**sites - 1 - sites - comb(sites, 2)
                if count > exempt:
                    idx = p.cellidx[a, 3]
                    deficit = 10 * count * p.r - 9 * p.dot(idx, idx)
                    if sites == 1:
                        assert count == 1
                        emit(25 * deficit - 160 * p.r)
                    else:
                        emit(15 * deficit - 10 * (count - exempt) * p.r)
        for d in self.r.degrees:
            a = self.r.groups[0, d]
            b = self.r.groups[1, d]
            c = self.r.groups[1, d[::-1]]
            emit(
                total(
                    10 * p.r - 9 * p.t - 9 * (p.v if not any(t[2] for t in p.n) else O) for p in a
                )
            )
            for mark in ("r", "t"):

                def sums(rows, weight=lambda p: 1):
                    return total(weight(p) * getattr(p, mark) for p in rows)

                def count(rows, j):
                    return sums(rows, lambda p: p.e[j])

                self.send("elem", "eq", sums(a, lambda p: 9 * p.e[0] + d[0]) - 10 * count(b, 0))
                if d[0] < d[1]:
                    self.send("elem", "eq", count(b, 1) - count(c, 1))
                for table, n in [(a, 9), (b, 10), (c, 10)]:
                    if n == 10 or min(d) > 1:
                        emit(sums(a) - n * sums(p for p in table if min(p.e) == 1))
        if ("elem.py", 110) in self.s.origins["pos"]:
            emit(30 * total(p.r for p in self.r.same if 1 in p.d) - self.r.one)

    def swap(self):
        # Sum over the old centre first, once with a common and once
        # with a private contact. The two sets of eligible partners
        # have sizes d-delta and 10-d.
        unit = lcm(*range(1, 11))
        commons, private = defaultdict(L), defaultdict(L)
        selfsq = -self.r.one
        cross = -self.r.one
        other = O
        for p in self.edges:
            selfsq += 10 * p.d[0] * p.en
            other += 10 * p.d[1] * p.en
            for z, h in enumerate((p.e, (0, p.e[0]))):
                commons[z, h] += 10 * unit * (p.d[z] - 1 + z) * p.en
                private[z, h] += 10 * unit * (10 - p.d[z]) * p.en
        for p in self.r.same:
            n = 9 * p.n[1][2]
            selfsq += n * p.dot(2, p.P(1))
            other += n * p.dot(2, p.P(2))
        for p in self.r.cross:
            if not p.edge:
                cross += 10 * p.n[2][2] * p.dot(2, p.P(2))
        other2 = other
        for z, records in enumerate((self.r.same, self.r.cross)):
            buckets = defaultdict(list)
            for p in records:
                h = p.e if not z else (0, p.e[1])
                m = tuple(c[2] for c in p.n[z + 1 :])
                coarse = tuple(3 + int(k > 3) for k in p.d)
                buckets[h, m, coarse].append(p)
            for key, group in buckets.items():
                h, m, d = key
                reverse = (h[::-1], m[::-1], d[::-1])
                k = h[z]
                n = m[0]
                side = 1 + z
                t = total(p.v for p in group)
                x = total(p.dot(2, p.N(side)) for p in group)
                a = 10 * self.v("four", "swap", z, key, "norm") if n else O
                if n:
                    commons[z, h] -= (9 + z) * (unit // n) * a
                if n == k:
                    self.send("swapped", "eq", a - t)
                else:
                    private[z, h] -= (9 + z) * (unit // (k - n)) * (t + a - 2 * x)
                if z:
                    if n:
                        self.send("swapped", "blocks", [[t, x], [x, a]])
                    other -= 10 * a
                    continue
                n2 = m[1]
                g = 10 * self.v("four", "swap", 0, min(key, reverse), "mix") if n and n2 else O
                selfsq -= 9 * a
                cross -= 9 * g
                if reverse < key or not (n or n2):
                    continue
                y = total(p.dot(2, p.N(2)) for p in group)
                b = 10 * self.v("four", "swap", 0, reverse, "norm") if n2 else O
                keep = [i for i, n0 in enumerate([1, n, n2]) if n0]
                self.send("swapped", "blocks", ix([[t, x, y], [x, a, g], [y, g, b]], keep))
        self.send("swapped", "eq", selfsq, cross, other)
        self.send("swapped", "pos", *commons.values(), *private.values())
        for d in self.r.degrees:
            h = 10 * total(p.dot(p.N(1), p.P(2, 1)) for p in self.r.groups[1, d] if p.edge)
            other2 -= h
            i = 1 + int(d > d[::-1])
            k = min(d, d[::-1])
            g, b = (self.v("twice", k, (j, i + 2)) for j in (i, i + 2))
            parts = defaultdict(list)
            for p in self.r.groups[1, d[::-1]]:
                if not p.edge:
                    parts[p.n[2][2], min(p.e[1], 4)].append(p)
            mat = [[h, g], [g, b]]
            for group in parts.values():
                col = [
                    10 * total(p.dot(2, F(p)) for p in group)
                    for F in (lambda p: p.N(2), lambda p: p.P(2))
                ]
                for j, row in enumerate(mat):
                    row.append(col[j] if j < 2 else O)
                mat.append(col + [O] * (len(mat) - 2) + [10 * total(p.v for p in group)])
            self.send("swapped_twice", "blocks", mat)
        self.send("swapped_twice", "eq", other2)

    def second(self, d):
        return 2 * self.v("d19", "half_second", min(d, d[::-1]))

    def path(self):
        def clip(d):
            return tuple(min(x, 4) for x in d)

        by_degree = defaultdict(list)
        for p in self.edges:
            tag = tuple(sorted((p.d, p.e)))
            marked = 2 * self.v("four", "marked_energy", tag)
            z = self.pair[dual(p.key)].en
            by_degree[p.d].append((z, marked))
            n, m = cap(p.d)
            self.send("pathcov", "pos", n * z - m * marked)
            if p.d <= p.e:
                self.send("pathcov", "blocks", [[p.r, p.x], [p.x, marked]])
        t0 = t1 = t2 = O
        for d in self.r.degrees:
            k, l = d
            c = self.second(d)
            z, b = (10 * total(seq) for seq in zip(*by_degree[d]))
            mass = total(p.t for p in self.r.groups[0, d])
            n, m = cap(d)
            self.send("pathcov", "pos", k * b - c, n * (k * z - mass) - m * (k * b - c))
            t0 += 2 * (l * b + c)
            t1 += 2 * l * c
            t2 += k * l * c
        buckets = defaultdict(list)
        for p in self.r.cross:
            if p.edge:
                continue
            j = p.cellidx[2, 3]
            m = p.n[2][2]
            key = (tuple(sorted([clip(p.d), clip(p.e)])), m)
            buckets[key].append((m * p.r, p.dot(1, j) + p.dot(2, j), p.dot(j, j)))
        for key, group in buckets.items():
            a, x, c = (10 * total(col) for col in zip(*group))
            f, g, h = [100 * self.v("four", "pathcov", 1, key, j) for j in range(3)]
            self.send("pathcov", "blocks", [[a, x, c], [x, f, g], [c, g, h]])
            t0 -= f
            t1 -= g
            t2 -= h
        self.send("pathcov", "blocks", [[t0, t1], [t1, t2]])

    def cycles(self):
        def group(d):
            a, b = d
            if a < 3:
                return 0
            if b < 3:
                return 1
            if a == 3:
                return 2 + int(b > 3)
            return 4

        def pair(d, h):
            return tuple(sorted([d, h]))

        # Products of two grouped sums of contact intensities.
        def Y(d, a, b, cross):
            if cross:
                return self.v("four", "inter", *min((d, a, b), (d[::-1], b, a)))
            return self.v("four", "intra", d, *sorted((a, b)))

        by = defaultdict(lambda: defaultdict(list))
        for p in self.edges:
            d, h = p.d, p.e
            key = pair(d, h)
            w = self.v("d19", "square", key)
            w2 = self.v("four", "edge4", key)
            u = 2 * self.v("four", "edge2", d, h)
            by[d][group(h)].append((w, p.en, w2, u))
            if d <= h:
                x, y = p.en, self.pair[dual(p.key)].en
                t = 2 * self.v("d19", "half_product", key)
                v = 2 * self.v("four", "edge2", h, d)
                self.send(
                    "wedges",
                    "blocks",
                    [[p.r, p.t, p.v, w], [p.t, u, t, x], [p.v, t, v, y], [w, x, y, w2]],
                )
                self.send("wedges", "pos", 10 * p.t - 9 * u, 10 * p.v - 9 * v, w - w2)

        def sums(d, a, j):
            return 10 * total(q[j] for q in by[d][a])

        for d in self.r.degrees:
            e = d[::-1]
            H = self.second(d)
            self.send("wedges", "eq", total(sums(d, a, 3) for a in by[d]) - d[0] * H)
            for k in [0, 1]:
                if k and d > e:
                    continue
                amount = self.v("four", "diag_mix" if k else "diag", d)
                for a, b in product(by[d], by[e if k else d]):
                    term = Y(d, a, b, k)
                    if k or a <= b:
                        self.send("wedges", "pos", term)
                    amount -= term
                self.send("wedges", "eq", amount)
            for a in by[d]:
                used = total(Y(d, a, b, int(i)) for i, h in enumerate((d, e)) for b in by[h])
                self.send("wedges", "pos", sums(d, a, 0) - used, Y(d, a, a, False) - sums(d, a, 2))
            if d <= e:
                freq, t = [total(getattr(p, k) for p in self.r.groups[0, d]) for k in ("r", "t")]
                terms = [(i, u, a) for i, u in enumerate([d, e]) for a in sorted(by[u])]
                tab = [[freq, t], [t, H]]
                for i, u, a in terms:
                    col = [sums(u, a, j) for j in range(2)]
                    for j in range(2):
                        tab[j].append(col[j])
                    tab.append(col + [Y(u, a, b, i != j) for j, v, b in terms])
                self.send("wedges", "blocks", tab)
        for dest, table in enumerate([self.r.same, self.r.cross]):
            buckets = defaultdict(list)
            for p in table:
                m = p.n[1 + dest][2]
                if not m:
                    continue
                a, b = (group(d[::-1] if dest else d) for d in (p.d, p.e))
                if a > b:
                    continue
                order = (pair(p.d, p.e), tuple(x[2] for x in p.n[1 + dest :]))
                alt = (pair(p.d[::-1], p.e[::-1]), order[1][::-1]) if not dest else order
                q = self.v("four", "norm", (dest, min(order, alt)), int(alt < order))
                buckets[a, b].append((p, m, q))
            for a, b in combinations_with_replacement(range(5), 2):
                paths = buckets[a, b]
                diagonal = O
                for d in self.r.degrees:
                    if a in by[d] and b in by[d[::-1] if dest else d]:
                        diagonal += Y(d, a, b, dest)
                        if not dest and a == b:
                            diagonal -= sums(d, a, 2)
                den = lcm(*(m for p, m, q in paths))
                row = den * diagonal - (9 + dest) * total((den // m) * q for p, m, q in paths)
                self.send("wedges", "eq" if den == 1 else "pos", row)
                if dest or all(m < 2 for p, m, q in paths):
                    continue
                defect = diagonal - 9 * total(q for p, m, q in paths)
                for sign in (-1, 1):
                    norm = O
                    for p, m, _ in paths:
                        if m < 2:
                            continue
                        q = self.pair[dual(p.key)]
                        x, y = p.pr[0, 1, 3], q.pr[0, 1, 3]
                        norm += p.dot(x, x) + q.dot(y, y) + 2 * sign * p.dot(x, p.pr[1, 1, 3])
                    self.send("fastcancel", "pos", 81 * norm - 20 * defect)


def compare_rows(s, r):
    test = Check(s, r)
    test.leaf()
    test.swap()
    test.path()
    test.cycles()
    test.report()
