"""Audit projected list variance and stratified variance against named variables.

Run with assertions enabled in search/unequal. Read the common coordinate
index of the selected model. Reconstruct rows independently from the
profile catalogue and coordinate definitions, without reading any pair,
spectral, incidence, quotient or list forms. Compare each coefficient to
the implemented Gram and scalar rows, including flipped equal-size views.

See JOINT_LIST_VARIANCE.md for the physical vectors. This compares the two
variance families only and does not check the other model conditions.
"""

import argparse
from collections import Counter, defaultdict
from functools import lru_cache

from index_joint import profiles
import joint_five
import joint_list_variance


def add(dst, src, weight=1):
    for k, v in src.items():
        dst[k] += weight * v


class Catalogue:
    def __init__(self, case):
        self.groups = defaultdict(set)
        self.pairs = defaultdict(list)
        for o, dest, edge, cells in profiles(case):
            ds = tuple(
                tuple(
                    c[i] + c[2] + int(edge and k == (dest if not i else 0))
                    for k, c in enumerate(cells)
                    if k != (dest if i else 0)
                )
                for i in [0, 1]
            )
            self.groups[o].add(ds[0])
            self.pairs[o, dest].append((edge, cells, *ds))
        self.groups = {k: sorted(v) for k, v in self.groups.items()}

    @staticmethod
    def names(o, dest, edge, cells):
        # Canonical two-root block. Return its labels and how to locate
        # our first mark and targets inside it.
        swapped = tuple((v, u, w) for u, v, w in cells)
        a, b, c = o
        if dest:
            tag, data, mark, swap = min(
                (o, cells, 0, False),
                ((b, a, c), (swapped[1], swapped[0], swapped[2]), 1, False),
            )
        else:
            tag, data, mark, swap = min(
                (o, cells, 0, False),
                (o, swapped, 1, False),
                ((a, c, b), (cells[0], cells[2], cells[1]), 0, True),
                ((a, c, b), (swapped[0], swapped[2], swapped[1]), 1, True),
            )
        return (tag, ((0, dest), ((0, 1),) if edge else (), data)), mark, swap

    @lru_cache(None)
    def single(self, o, d):
        # 100 times a rooted Gram, on the orthogonal complement of A.
        # The four transfer columns for B,C lie successively in B,C,C,B.
        a, b, c = o
        proj = (1, 2, 3, 4, 7, 8)
        out = defaultdict(Counter)
        # Expanding a list against a single transfer outside A gives
        # G[1,U/V]. Reversing an edge sends V to -z, up to complex
        # conjugation. The state coefficient is real on both ends.
        for i in (0, 1):
            o1 = ((a, b, c), (a, c, b))[i]
            d1 = (d, d[::-1])[i]
            for edge, _, h, e in self.pairs[o1, 1]:
                if not edge or h != d1:
                    continue
                for j in (0, 1):
                    forward = (o1, d1, e, 1, 2 if i == j else 3)
                    reverse = ((o1[1], a, o1[2]), e, d1, 1, 2 if i == j else 4)
                    sign = -1 if i != j and reverse < forward else 1
                    out[i, j + 2]["inc_edge", *min(forward, reverse)] += 100 * o1[1] * sign
        # Ordinary list and single-transfer diagonals by projected
        # cells of a distinct pair in the root context.
        for edge, cells, h, _ in self.pairs[o, 0]:
            if d != h:
                continue
            base, mark, swap = self.names(o, 0, edge, cells)
            row = 3
            for side, data in enumerate(base[1][2][1:]):
                i = side ^ swap
                for mask, num in enumerate(data, 1):
                    if not num:
                        continue
                    if mask & (1 << mark):
                        out[i, i][*base, row, row] += 10
                        out[i + 2, i + 2][*base, "norm", mark, row] += 10
                    row += 1
        # Terms involving second transfers, before projection.
        for i, j, uv in [
            (0, 4, (1, 3)),
            (1, 5, (2, 4)),
            (2, 4, (3, 3)),
            (3, 5, (4, 4)),
            (4, 4, (3, 3)),
            (5, 5, (4, 4)),
            (4, 5, (7, 8)),
        ]:
            out[i, j][o, "twice", d, uv] += 10
        # All other unseen entries vanish by triangle freedom or
        # have already been replaced with a mixed G term.
        for i, u in enumerate(proj):
            for j, v in enumerate(proj[i:], i):
                if i < 2 and 2 <= j <= 3:
                    continue
                x, y = sorted(((u - 1) ^ 1, (v - 1) ^ 1))
                nm = min((o, d, u, v), ((a, c, b), d[::-1], x + 1, y + 1))
                out[i, j]["inc_A", *nm] -= 100
        return out

    def mean(self, o):
        # 100 times the Gram of the two summed, projected lists.
        a, b, c = o
        gram = defaultdict(Counter)
        for i, (n, m) in enumerate(((b, c), (c, b))):
            tag = (n, a, m)
            for d in self.groups[tag]:
                w = 20 * n * d[0] ** 2
                gram[i, i]["spectral", "root", "t", *min((tag, d), ((n, m, a), d[::-1]))] += w
                gram[i, i]["spectral", "root", "w", tag, d] -= w
            for edge, cells, d, h in self.pairs[tag, 0]:
                if cells[1][2]:
                    base, _, swap = self.names(tag, 0, edge, cells)
                    gram[i, i][*base, "cross", 1 + int(swap)] -= 10 * n * (n - 1) * d[0] * h[0]
        for edge, cells, d, h in self.pairs[(b, c, a), 1]:
            base, _, _ = self.names((b, c, a), 1, edge, cells)
            w = 10 * b * c * d[1] * h[1]
            if edge:
                gram[0, 1][*base, "x"] += w
            if cells[2][2]:
                gram[0, 1][*base, "cross", 2] -= w
        return gram

    def pairing(self, o):
        # 100 <(I-A) W_list, P_transfer F_degree>, summed within each degree.
        a, b, c = o
        out = defaultdict(Counter)
        for i, (n, m) in enumerate(((b, c), (c, b))):
            left, right = (a, n, m), (n, a, m)
            for edge, cells, h, e in self.pairs[left, 1]:
                d = h[::-1] if i else h
                w = a * n * (e[0] - 3)
                base, _, _ = self.names(left, 1, edge, cells)
                edge_label = (base[0], 1, True, base[1][2])
                key = (
                    ("joint", "half_product", edge_label)
                    if edge
                    else ("spectral", "pair", "product", 1, base[0], base[1][2], -1)
                )
                for j in (0, 1):
                    z = out[i, d, j]
                    z[key] -= 2 * w
                    if i == j and edge:
                        z[*base, "x"] += 10 * w
                    if i != j and cells[2][2]:
                        z[*base, "cross", 2] += 10 * w
            # Reconstruct the quotient entries using e[0] minus the
            # last right-class degree. The right sums of centered
            # projected classes are exactly zero before averaging.
            R = self.groups[right]
            L = self.groups[left]
            for h in L[:-1]:
                for e in R[:-1]:
                    for j in (0, 1):
                        f, r = (0, 0) if i == j else (1, 2)
                        key = ("quotient", "full", *min((left, h, e, f), (right, e, h, r)))
                        w = 25 * (R[-1][0] - e[0])
                        for label, sgn in ((h, 1), (L[-1], -1)):
                            out[i, label[::-1] if i else label, j][key] += sgn * w
        return out

    def gram(self, o, strata):
        mean = self.mean(o)
        cross = self.pairing(o) if strata else None
        degrees = self.groups[o]
        cols = [(i, None) for i in range(6)]
        if strata:
            cols = [cols[j] for j in (0, 1, 4, 5)] + [(i, d) for d in degrees for i in (2, 3)]
        for row, (i, d) in enumerate(cols):
            for col, (j, e) in enumerate(cols):
                entry = Counter()
                for h in degrees:
                    if d in (h, None) and e in (h, None):
                        add(entry, self.single(o, h)[min(i, j), max(i, j)], o[0] ** 2)
                if i < 2 and j < 2:
                    add(entry, mean[min(i, j), max(i, j)], -1)
                if i < 2 and e is not None:
                    add(entry, cross[i, e, j - 2], -1)
                if j < 2 and d is not None:
                    add(entry, cross[j, d, i - 2], -1)
                yield row, col, entry


def check(case):
    cat = Catalogue(case)
    s = joint_five.model(case, unit=False)
    names = {j: k for k, j in s.ids.items()}
    for strata, method in enumerate((joint_list_variance.apply, joint_list_variance.split)):
        start = len(s.pos)
        top = len(s.blocks)
        method(s)
        assert len(names) == len(s.ids) and len(s.pos) == start + 2 and len(s.blocks) == top + 2
        for h0, o in enumerate(((10, 10, 11), (11, 10, 10))):
            m = s.blocks[top + h0]
            w = [3, 3, 2, 2, 2, 2]
            if strata:
                w = w[:4]
                for h, k in cat.groups[o]:
                    w.extend([3 * (4 - h) + 2 * (4 - k), 3 * (4 - k) + 2 * (4 - h)])
            assert len(m) == len(w) and all(len(r) == len(w) for r in m)
            scalar = Counter()
            for i, j, ref in cat.gram(o, strata):
                got = Counter({names[z]: v for z, v in m[i][j].items()})
                if got != ref:
                    print("excess", list((got - ref).items())[:12])
                    print("missing", list((ref - got).items())[:12])
                    raise ValueError((case, strata, o, i, j))
                add(scalar, ref, w[i] * w[j])
            got = Counter({names[z]: v for z, v in s.pos[start + h0].items()})
            assert got == scalar
            print(
                case,
                "strata" if strata else "base",
                o,
                len(w) ** 2,
                "entries and one scalar agree",
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cases", nargs="+", choices=["YZ", "XYZ"])
    for case in p.parse_args().cases:
        check(case)
