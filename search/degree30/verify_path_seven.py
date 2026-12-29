"""Reverse contact counts at a two-edge path opposite a (7,2) event."""

import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path

from model import System, total
from verify_seven_leaf import Local, FIXED, CONTEXTS, N
from verify_nested_seven import Coupled, lift, verify


class PathBase(Local):
    """Fixed labels x, b, d, u, v, w. The middle column is v."""

    swap = ()
    all_blocks = True

    def __init__(self, k, m, h):
        System.__init__(self)
        self.edges = {(0, 1), (0, 2), (1, 3), (1, 4), (2, 4), (2, 5)}
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1 - c) for i in range(N) for c in range(3) if CONTEXTS[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        self.extra = {}
        for c in range(3):
            self.extend(c)
        # Redundant nonnegative sum of a mass surplus and a variance.
        mass = total(self.g((i,), ()) for i in FIXED[2])
        self.pos.append(1000 * (mass - self.one) + 100 * self.variance(self.g, FIXED[2], 2))
        for d, size in [((1, 2), k), ((1,), m), ((2,), h), ((), 9 - k - m - h)]:
            data = [h for pat, h in self.extra.items() if tuple(v for v in pat if v < 3) == d]
            for u, v in combinations_with_replacement(self.base, 2):
                self.eq.append(total(h(u, v) for h in data) - size * self.g(u, v))
        self.eq = [f for f in self.eq if any(f.values())]

    def patterns(self, c):
        for pat in super().patterns(c):
            if c == 0 and not all(
                i in pat or any((i, j) in self.edges for j in pat) for i in [1, 2]
            ):
                continue
            if c == 2 and (4 in pat and (3 in pat or 5 in pat)):
                continue
            yield pat

    def gram(self, c, pat):
        g = super().gram(c, pat)
        if c == 0:
            self.extra[pat] = g
        return g


class SevenPath(Coupled):
    """C groups x,P,L,J,Q and column groups b,d,R,H,u,v,w."""

    def __init__(s, k, m, h):
        System.__init__(s)
        s.cap = 1
        s.choices = (7, 8)
        s.groups = ((5, 6, 7), (8, 9, 10, 11))
        s.Y = sum(s.groups, ())
        s.opp = {v: t for t, l in enumerate(s.groups) for v in l}
        s.N = [1, k, m, h, 9 - k - m - h, 1, 1, 8, 7, 1, 1, 1]
        s.I = [a for a in range(5) if s.N[a]]
        # 0 absent, 1 complete, 2 unspecified
        s.inc = {
            5: (1, 1, 1, 0, 0),
            6: (1, 1, 0, 1, 0),
            7: (0, 2, 2, 2, 2),
            8: (1, 2, 2, 2, 2),
            9: (0, 0, 0, 1, 2),
            10: (0, 0, 0, 0, 2),
            11: (0, 0, 1, 0, 2),
        }
        s.required = {4: [(9, 10), (10, 11)]}
        s.build_tables()

    def complete(s, a, b):
        return {a, b} in ({5, 8}, {6, 8})

    def link(s):
        def group(pat):
            if 1 in pat:
                return 1 if 2 in pat else 2
            return 3 if 2 in pat else 4

        columns = {5: (1,), 6: (2,), 9: (3,), 10: (4,), 11: (5,)}
        s.identify(PathBase(s.N[1], s.N[2], s.N[3]), columns, group)


class Split(SevenPath):
    """Does a Q row see an end of the path?"""

    def __init__(s, k, m, h, level):
        s.level = level
        super().__init__(k, m, h)

    def table_for(s, g):
        if g in (9, 10, 11) and s.level == 0:
            s.inc[g] = s.inc[g][:4] + (int(g == 10),)
        tbl = super().table_for(g)
        if g == 7:
            # Both pairs have witnesses by Theorem 3.93ac.
            for d, (c, *_) in tbl.items():
                if not d[4] and not min(d[2], d[3]):
                    s.eq.append(c)
        return tbl

    def link(s):
        super().link()
        L = s.L

        def weight(c, p):
            return L.var(c, p, (), ())

        def affected(p):
            return 1 not in p and 2 not in p and p != (4,)

        a = lift(total(weight(0, p) for p in L.patterns(0) if affected(p)), s.offset)
        if s.level == 1:
            s.pos.append(a - s.one)
            return
        s.eq.append(a)

        def mask(d):
            # In this branch u,v,w meet just J,Q,L respectively.
            miss = (d[3], d[4], d[2])
            return tuple(i for i, t in enumerate(miss, 3) if not t)

        for p in L.patterns(2):
            D = [d for d in s.cols[7] if mask(d) == p]
            s.eq.append(total(s.table[7][d][0] for d in D) - lift(weight(2, p), s.offset))
            s.eq.append(total(s.table[7][d][1] for d in D) - lift(L.var(2, p, (), (6,)), s.offset))


EXTENDED = {(3, 1, 1), (2, 1, 3), (2, 2, 3), (1, 2, 4), (1, 1, 4), (0, 3, 4), (0, 3, 5)}
SPLIT = {(1, 3, 3)}
CASES = [
    (k, m, h) for k in range(6) for m in range(1, 7 - k) for h in range(m, 7 - k) if k + m + h <= 8
]
REMAINING = [
    (k, m, h)
    for k, m, h in CASES
    if k <= 2 and k + h <= 4 and 3 <= k + m + h <= 6
]


def checks():
    for case in CASES:
        if case in REMAINING:
            continue
        if case in SPLIT:
            for level in (0, 1):
                yield (*case, level), Split
        else:
            yield case, SevenPath if case in EXTENDED else PathBase


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("path_seven.json.gz"), "rt") as stream:
        certificates = json.load(stream)
    for (case, cls), cert in zip(checks(), certificates, strict=True):
        s = cls(*case)
        print(case, cls.__name__, len(s.ids), len(s.blocks), verify(s, cert))
    print("Remaining profiles:", REMAINING)
