"""One certificate for Theorem 3.93j, without a lower bound on probabilities."""

import gzip
import json
from collections import defaultdict
from pathlib import Path

from model import Form, total
from projections import Projected
from verify_minimum import DEGREES, Minimum
from verify_wide import verify

FILE = Path(__file__).with_name("reflected_minimum.json.gz")


class Maximal(Minimum):
    def mass(self, x, r):
        self.pos.extend([x, 10 * r - 9 * x])

    def profile(self, c, edges, counts):
        if (c, edges, counts) in self.pairs:
            return Projected.profile(self, c, edges, counts)
        empty = Form(), [[Form()] * 3] * 3, []
        if c[1] == 0:
            b, k = counts[1:]
            if not (b[0] or b[1]):
                return empty
            if bool(b[0]) != bool(k[1]) or bool(b[1]) != bool(k[0]):
                return empty
        elif not edges and not counts[2][2]:
            return empty
        return super().profile(c, edges, counts)

    def edge_totals(self, dest, d, mask):
        table = super().edge_totals(dest, d, mask)
        if mask == 1:
            return table
        return {0: [total(v[j] for v in table.values()) for j in range(7)]}

    def split(self, vals, keys, label):
        yield 0, vals

    def grouped(self, d):
        Projected.grouped(self, d)
        for dest in [0, 1]:
            g = self.blocks[dest - 2]
            cols = defaultdict(list)
            for i, p in enumerate(self.rows(dest, d)):
                name = p.edges, tuple(a[2] for a in p.counts)
                cols[name].append(i + 6)
            ids = [[i] for i in range(1, 6)] + list(cols.values())
            self.blocks[dest - 2] = [
                [total(g[i][j] for i in left for j in right) for right in ids] for left in ids
            ]


def reflected_block(s, d):
    """Reflect the five leading vectors in C, then append A-partner sums."""
    groups = defaultdict(lambda: [Form() for _ in range(6)])
    top = [[Form() for _ in range(5)] for _ in range(5)]
    for p in s.rows(0, d):
        lead = [[1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), p.proj(0, 2)]
        col = groups[p.counts[1][2], p.counts[2][2]]
        for i, row in enumerate(lead):
            for j, other in enumerate(lead):
                top[i][j].add(p.inner(row, other))
            col[i].add(p.inner(row, p.proj(1, 2)), 18).add(p.inner(row, [2]), -9)
        col[-1].add(p.g[2][2], 9)
    # The extra singleton in A is the first event itself.
    groups["root"] = [2 * row[4] - row[0] for row in top] + [top[0][0]]
    cols = list(groups.values())
    g = [row + [v[i] for v in cols] for i, row in enumerate(top)]
    for i, v in enumerate(cols):
        g.append(v[:-1] + [z[5] if i == j else Form() for j, z in enumerate(cols)])
    return g


def problem():
    s = Maximal()
    s.build(DEGREES)
    for d in DEGREES:
        s.blocks.append(reflected_block(s, d))
    return s


if __name__ == "__main__":
    verify(problem(), json.loads(gzip.decompress(FILE.read_bytes())))
