"""Additional checks of the directional assembler on the formal (10,10,11) input.

Restrict the records to the 443 observed profiles in one fixed graph.
All equality rows must be identities on that input. Positivity is not tested.
"""

from collections import defaultdict
from itertools import combinations, product
from unittest.mock import patch

import joint_five
import joint_neighbor_frame
import joint_neighbor_projection
import joint_neighbor_root
import joint_quotient
import tt_high_residual
from review_joint import A, B, C, N, P, Q, Vec, degree, dot, f, ip, mul, orders, p, psi, sumf
from review_joint_columns import Audit, accum, classes, gram


def centred(v):
    return v - P([31], v)


def portions(i, targets, other):
    # All unmerged cells followed by the residual cell, with the
    # already marked context subtracted in a cross-context profile.
    n, z = [], []
    last = psi
    tail = f[i].scale(-3)
    for side in targets:
        x = sumf(N[i] & side)
        y = P(side, f[i]).scale(3)
        if side == other:
            last -= x.scale(2)
        else:
            last -= x
            tail += y
            n.append(x)
            z.append(y)
    n.append(last)
    z.append(tail)
    return n, z, [x - y for x, y in zip(n, z, strict=True)]


class Strong(Audit):
    def assemble(self):
        super().run()
        self.rectangles()
        self.simplex()
        # The production build changes only by using the observed records.
        assert self.pairs.keys() <= joint_five.records("XYZ")
        with patch.object(joint_five, "records", return_value=self.pairs):
            full = joint_five.model("XYZ", fixed={"X": 2, "Y": 8, "Z": 2}, edges=34)
        joint_five.localize(full, cycles=True)
        self.values = {full.ids[k]: self.values[j] for k, j in self.s.ids.items()}
        self.s = full
        self.names = {i: k for k, i in full.ids.items()}
        self.start = 0
        self.additional()
        assert self.values.keys() == set(self.s.ids.values())
        self.equations("directional")
        print(len(self.values), "coordinates for the full assembly", flush=True)

    def additional(self):
        for key, index in self.s.ids.items():
            if index in self.values:
                continue
            val = Q(0)
            if key[0] == "pair_t2":
                _, dest, o, n = key
                num = o[0] * (o[1] if dest else o[0] - 1) * 2
                val = (
                    100 * sum(p[i] ** 2 for _, _, _, i, _, _ in self.pairs[o, dest, False, n]) / num
                )
            elif key[0] == "quotient":
                _, mode, o, d, h, k = key
                assert mode == "full"
                for a, b, c in orders[o]:
                    v = centred(sumf({i for i in a if degree(i, b, c) == d}))
                    w = centred(sumf({j for j in b if degree(j, a, c) == h}))
                    x, y = ((b, a), (c, a), (b, c))[k]
                    val += 2 * ip(P(x, v), P(y, w))
            else:
                assert key[0] == "tt_rescale"
                _, o, dest, edge, n, side, label = key
                num = o[0] * (o[1] if dest else o[0] - 1) * 2
                for a, b, c, i, j, _ in self.pairs[o, dest, edge, n]:
                    x = (a, b, c)[side]
                    delta = 1 - 9 * p[i]
                    if label.startswith("source"):
                        u = sumf(x & N[i])
                        w = P(x, f[i]).scale(3)
                        value = (
                            ip(u - w, u - w) / delta
                            if label == "source_r"
                            else ip(w, w) / (1 - delta)
                        )
                    else:
                        u = sumf(x & N[j]) if label == "target_n" else P(x, f[j]).scale(3)
                        value = delta * ip(u, u)
                    val += value / num
            self.values[index] = val

    def rescaled(self):
        for o, row in tt_high_residual.profiles(self.s):
            dest = row.colours[1]
            facts = self.pairs[o, dest, bool(row.edges), row.counts]
            num = 2 * o[0] * (o[1] if dest else o[0] - 1)
            for complement in (False, True):
                block = tt_high_residual.rescaled(self.s, o, row, complement)
                expected = defaultdict(Q)
                for a, b, c, i, j, _ in facts:
                    _, z, r = portions(i, (b, c), b if dest else None)
                    _, z1, r1 = portions(j, (a if dest else b, c), a if dest else None)
                    vecs = (z if complement else r) + r1 + z1
                    w = 9 * p[i] if complement else 1 - 9 * p[i]
                    for k, u in enumerate(vecs):
                        for l, v in enumerate(vecs):
                            power = int(k >= len(z)) + int(l >= len(z))
                            expected[k, l] += ip(u, v) * (1 / w, 10, 100 * w)[power] / num
                self.compare("rescaled", range(len(block)), block, expected)

    def quotient(self):
        start = len(self.s.blocks)
        joint_quotient.apply(self.s)
        blocks = iter(self.s.blocks[start:])
        for o in self.s.views:
            for d in sorted(d for side, d in self.roots if side == o):
                group = defaultdict(Q)
                partners = set()
                for a, b, c, i in self.roots[o, d]:
                    u, v = P(b, f[i]), P(c, f[i])
                    for j in b - N[i]:
                        h = degree(j, a, c)
                        partners.add(h)
                        cols = [P(b, v), u - P(a, u), v - P(a, v), P(c, u)]
                        terms = {k: dot(f[j], t) for k, t in enumerate(cols)}
                        terms[h] = (p[i] * p[j], 0)
                        accum(group, gram(terms, fn=mul), 50 / (p[i] * p[j]))
                if len(partners) > 1:
                    self.compare("nonedge", list(range(4)) + sorted(partners), next(blocks), group)
        cols = self.retained()
        table = defaultdict(Q)
        for D in ((A, B, C), (B, A, C)):
            shape = classes(D)
            groups = {i: centred(sumf([j for j, h in shape.items() if h == i])) for i in cols}
            mapped = {(i, x): P(K, t) for i, t in groups.items() for x, K in enumerate(D)}
            accum(table, gram(mapped), 50)
        labels = list(product(cols, range(3)))
        self.compare("quotient", labels, next(blocks), table)
        constrained = {(u, v): x * (41 * (u[1] == v[1]) - 20) for (u, v), x in table.items()}
        self.compare("quotient frame", labels, next(blocks), constrained)
        assert next(blocks, None) is None
        self.equations("quotient")

    def retained(self):
        return [
            (x, d)
            for x, o in enumerate(((10, 10, 11), (10, 10, 11), (11, 10, 10)))
            for d in sorted(d for side, d in self.roots if side == o)[:-1]
        ]

    def class_sums(self):
        keep = self.retained()
        full = sorted({h for D in ((A, B, C), (B, A, C)) for h in classes(D).values()})
        order = list(product(range(3), keep))
        raw = [(g, x) for x, g in order]
        extra = [(g, x) for x in range(2) for g in [None] + keep]
        keys = raw + extra
        frame = defaultdict(Q)
        roots = defaultdict(lambda: defaultdict(Q))
        projections = defaultdict(lambda: defaultdict(Q))
        for D in ((A, B, C), (B, A, C)):
            shape = classes(D)
            counts = {g: sum(h == g for h in shape.values()) for g in full}
            counts[None] = 1
            q = {(g, j): sum(shape[i] == g for i in N[j] | {j}) for g in full for j in shape}
            Y = {
                (g, x): sum((f[j].scale(q[g, j]) for j in a), Vec())
                for g in full
                for x, a in enumerate(D)
            }

            # Test the target-centered frame inequality by splitting into
            # off-state columns, scalar state coefficients and deficit variance.
            vecs = []
            for g, x in raw:
                n = sum(q[g, j] for j in D[x])
                r = 9 if len(D[x]) == 10 else 8
                vecs.append(Y[g, x].scale(90) - psi.scale(r * n))
            vecs.extend(psi.scale(10 * counts[g]) for g, x in extra)
            for k, (g, x) in enumerate(keys):
                for h, (w, y) in enumerate(keys):
                    u, v = vecs[k], vecs[h]
                    state = ip(u, psi) * ip(v, psi)
                    value = (41 * (x == y) - 20) * (ip(u, v) - state) + (60 * (x == y) - 20) * state
                    if k < len(raw) and h < len(raw) and x == y:
                        value += 19 * sum(
                            (10 - 90 * p[j])
                            * (10 - 90 * p[l])
                            * (q[g, j] - q[g, l])
                            * (q[w, j] - q[w, l])
                            for j, l in combinations(D[x], 2)
                        )
                    frame[k, h] += value / 2

            for x in (0, 2):
                primary = [(g, k) for g in full if g[0] == x for k in range(4)]
                for i in D[x]:
                    marks = [
                        1,
                        10 * p[i],
                        *(sum(10 * p[j] for j in N[i] & a) for a in D if i not in a),
                    ]
                    row = [marks[k] if shape[i] == g else 0 for g, k in primary]
                    row.extend(counts[g] for g in keep)
                    row.extend(q[g, i] for g in keep if g[0] != x)
                    nonzero = {j: t for j, t in enumerate(row) if t}
                    accum(roots[x], gram(nonzero, fn=lambda a, b: a * b), Q(1, 2))
            for targets in ((0,), (2,), (0, 1), (0, 2)):
                cols = [psi] + [Y[g, g[0]] for g in keep]
                cols.extend(
                    Y[g, x] for g in keep if g[0] not in targets for x in range(3) if x != g[0]
                )
                cols.extend(P(D[x], Y[g, g[0]]) for g in keep for x in targets if x != g[0])
                accum(projections[targets], gram(dict(enumerate(cols))), 50)
        joint_neighbor_frame.apply(self.s, lift=True)
        self.compare("neighbor frame", range(len(keys)), self.s.blocks[-1], frame)
        joint_neighbor_root.apply(self.s, augment=False)
        for x, block in zip((0, 2), self.s.blocks[-2:], strict=True):
            self.compare("neighbor root", range(len(block)), block, roots[x])
        start = len(self.s.blocks)
        joint_neighbor_projection.apply(self.s, quotient=True)
        for key, block in zip(projections, self.s.blocks[start:], strict=True):
            self.compare("neighbor projection", range(len(block)), block, projections[key])
        self.equations("neighbor")


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Strong()
    d.assemble()
    d.rescaled()
    d.quotient()
    d.class_sums()
    print(dict(d.tests))


if __name__ == "__main__":
    run()
