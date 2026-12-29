"""Degree seven with minimum directed degree three. See SEVEN_SHADOW.md."""

import argparse
import gzip
import json
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

from unequal import Bank, Form, total
from verify import verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    # s >= 2. Interchange the three y_i so that t is nondecreasing.
    for s, profiles in [
        (2, ("111", "112", "113", "122")),
        (3, ("111", "112")),
        (4, ("111",)),
    ]:
        for t in profiles:
            yield f"{s}-{t}", s, tuple(map(int, t)), ()
    # s = 1. First exclude two types of double contacts, then mark the trio.
    for masks in [(3,), (9,), (1, 2, 4)]:
        yield f"z{masks}", 1, (2, 2, 2), masks


def pattern(s, t, masks):
    # T = three y_i, marked z with exact masks in U, remainder.
    # A = x, optional group of other common neighbors, D_i, E.
    # B = b_i, b_*, W.
    x = 4 + len(masks)
    d = x + 1 + (s > 1)
    b = d + 4
    classes = [range(x), range(x, b), range(b, b + 5)]
    sizes = [1] * (x - 1) + [11 - x]  # 10 - (x - 1)
    sizes += [1] + ([s - 1] if s > 1 else []) + list(t) + [10 - s - sum(t)]
    sizes += [1, 1, 1, 1, 7]
    assert [sum(sizes[i] for i in J) for J in classes] == [10, 10, 11]
    context = {i: a for a, J in enumerate(classes) for i in J}

    def relation(i, j):
        # 0 = forbidden, 1 = complete, None = undecided
        i, j = sorted((i, j))
        if context[i] == context[j]:
            return 0
        if i < 3:  # y_i
            return int(x <= j < d or j == d + i or b <= j < b + 4 and j != b + i)
        if i < x:  # z or the remainder of T
            if j == x:
                return 0
            if i == x - 1 or j == b + 4:
                return None
            mask = masks[i - 3]
            if j >= b:
                return int(bool(mask & (1 << (j - b))))
            if d <= j < b and mask & (1 << (j - d)):
                return 0  # z misses D_i on contact b_i, E on contact b_*
            return None
        if i < d:  # x and any other common neighbors of Y
            if j != b + 4:
                return 0
            return 1 if i == x else None
        if j == b + 4:
            return None
        if i < d + 3:
            return int(i - d == j - b)
        if j == b + 3 and sizes[i] == 3:
            return 1  # b_* needs three neighbors in E
        return None

    autos = []
    for p in permutations(range(3)):
        if tuple(t[i] for i in p) != t:
            continue
        if len(masks) == 1:
            m = masks[0]
            if any(bool(m & (1 << i)) != bool(m & (1 << p[i])) for i in range(3)):
                continue
        q = list(range(len(sizes)))
        for start in [0, d, b] + ([3] if len(masks) == 3 else []):
            q[start:start+3] = [start + i for i in p]
        assert all(sizes[i] == sizes[q[i]] for i in q)
        assert all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q)
        autos.append(q)
    return sizes, classes, relation, autos


class Model(Bank):
    def __init__(self, sizes, classes, relation, autos):
        super().__init__((10, 10, 11))
        self.n, self.C, self.adj, self.autos = sizes, classes, relation, autos
        self.V = range(len(sizes))
        self.c = {i: a for a, J in enumerate(classes) for i in J}
        self.N = {i: [j for j in self.V if relation(i, j) != 0] for i in self.V}

    def red(self, *indices):
        # Average over relabelings of the displayed pattern.
        return min(tuple(g[i] for i in indices) for g in self.autos)

    def p(self, i):
        return self.var("p", *self.red(i))

    def bare(self, i, j):
        if i == j:
            return self.p(i)
        if self.adj(i, j) == 0:
            return Form()
        return self.var("u", *min(self.red(i, j), self.red(j, i)))

    def gram(self, x, y):
        # (i,h) means R_h f_i, including (i,i) for f_i.
        i, h = x
        j, k = y
        if h != k:
            if self.adj(h, k) == 0:
                return Form()
            if i != h and self.adj(i, k) == 1:
                return Form()
            if j != k and self.adj(j, h) == 1:
                return Form()
            if i == h and j == k:
                return self.bare(i, j)
            if i == h:
                return self.gram((i, k), y)
            if j == k:
                return self.gram(x, (j, h))
            if i == j and self.n[i] == 1:
                return Form()
        else:
            if i == h or j == k:
                return self.bare(i, j)
            if self.adj(i, j) == 1:
                return Form()
        return self.var("g", *min(self.red(i, h, j, k), self.red(j, k, i, h)))

    def restricted_gram(self, cols, dep):
        # Sums over the group and differences under one transposition.
        # Independence is only a size optimization. Every selected row is
        # an explicit integer combination, whether or not dep has full rank.
        n = len(self.n)
        flip = next(q for q in self.autos if q != list(range(n))
                    and all(q[q[i]] == i for i in self.V))
        for alt in (True, False):
            pivots = {}
            rows = []
            for i, h in cols:
                if alt:
                    row = Form({(i, h): 1}) - Form({(flip[i], flip[h]): 1})
                else:
                    row = total(Form({(q[i], q[h]): 1}) for q in self.autos)
                v = total(k * Form(dep.get(y, {y: 1})) for y, k in row.items())
                for j, w in pivots.items():
                    if v.get(j):
                        v.add(w, -v[j])
                nz = [j for j, k in v.items() if k]
                if nz:
                    j = min(nz)
                    pivots[j] = Form((k, Fraction(v[k], v[j])) for k in nz)
                    rows.append(row)

            def entry(x, y):
                return total(r * t * self.gram(i, j)
                             for i, r in x.items() for j, t in y.items())

            self.blocks.append([[entry(x, y) for x in rows] for y in rows])

    def build(self):
        n, p, G = self.n, self.p, self.gram
        cols = [(i, i) for i in self.V] + [(i, h) for h in self.V for i in self.N[h]]

        def last(J):
            return max(J, key=lambda i: n[i])

        dep = {}
        for h in self.V:
            for J in self.C:
                if h in J:
                    continue
                roots = [i for i in J if self.adj(i, h) != 0]
                for x in cols:
                    self.eq.append(G(x, (h, h)) - total(G(x, (i, h)) for i in roots))
                omit = last(roots)
                dep[omit, h] = {(h, h): 1, **{(i, h): -1 for i in roots if i != omit}}
        for J in self.C[1:]:
            omit = last(J)
            dep[omit, omit] = {**{(i, i): 1 for i in self.C[0]},
                               **{(i, i): -1 for i in J if i != omit}}
        self.restricted_gram(cols, dep)

        for J in self.C:
            self.eq.append(total(p(i) for i in J) - self.one)
        for i in self.V:
            self.pos.append(n[i] * self.one - 9 * p(i))
            if n[i] == 1:
                continue

            def tr(h):
                return self.var("tr", *self.red(i, h))

            def rem(h, k):
                if h == k == i:
                    value = n[i] * p(i)
                elif h == i or h == k:
                    value = tr(k)
                elif k == i:
                    value = tr(h)
                else:
                    value = Form()
                return value - G((i, h), (i, k))

            J = [i] + self.N[i]
            self.blocks.append([[rem(h, k) for k in J] for h in J])

        def projected(i, a):
            return [(i, j) for j in self.N[i] if self.c[j] == a]

        for J in self.C:
            a, b = [t for t in range(3) if t != self.c[J[0]]]
            for count in range(2, len(J)):
                for U in combinations(J, count):
                    cross = total(G(u, v) for i in U for j in U
                                  for u in projected(i, a) for v in projected(j, b))
                    size = sum(n[i] for i in U)
                    self.pos.append((size - 1) * total(p(i) for i in U) - 8 * cross)
        self.dedup()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for label, s, t, masks in cases():
        print(label)
        model = Model(*pattern(s, t, masks))
        model.build()
        if generate:
            import joint_solve as js
            dual = js.solve(model, {}, eps=1e-8, shift=True)
            js.polish(model, {}, dual)
            certs[label] = js.round_dual(model, dual, 10**11, target=False)
        verify(model, certs[label])
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(),
                                       mtime=0))


if __name__ == "__main__":
    main()
