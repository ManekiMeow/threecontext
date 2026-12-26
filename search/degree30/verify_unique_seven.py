"""Reflected projections and the unique (7,2) event."""

import gzip
import json
from math import lcm
from pathlib import Path

from model import System, total
from verify_path_seven import PathBase, SevenPath, REMAINING
from verify_seven_leaf import CONTEXTS, N
from verify_nested_seven import ZERO, couple, diag, principal, verify


class LocalPath(PathBase):
    """The local path without a fixed reverse profile."""

    def __init__(s):
        System.__init__(s)
        s.edges = {(0, 1), (0, 2), (1, 3), (1, 4), (2, 4), (2, 5)}
        s.base = [()] + [(i,) for i in range(N)]
        s.base.extend((i, -1 - c) for i in range(N) for c in range(3) if CONTEXTS[i] != c)
        for i, j in sorted(s.edges):
            s.base.extend([(i, j), (j, i)])
        s.g = s.gram(None, ())
        s.extra = {}
        for c in range(3):
            s.extend(c)
        s.eq = [f for f in s.eq if any(f.values())]


def local(test):
    s = LocalPath()
    x, b, d, u = [s.g((i,), ()) for i in range(4)]
    if test == "triple":
        s.pos.append(x + b + d - 2 * s.one)
    if test == "pair":
        s.pos.append(5 * b + 5 * d - 8 * s.one)
    if test == "empty":
        s.eq.append(s.extra[1, 2]((), ()))
        s.pos.append(2 * x - s.one)
    if test == "occupied":
        g = s.extra[1, 2]
        s.blocks.append([[g(a, c) - s.g(a, c) for a in s.base] for c in s.base])
        s.pos.append(2 * x - s.one)
    if test == "end":
        bank = [g for p, g in s.extra.items() if 3 in p]
        s.eq.extend(total(f(a, c) for f in bank) - 7 * s.g(a, c) for a, c in diag(s.base))
        s.pos.append(s.one - 2 * u)
        s.eq = [f for f in s.eq if any(f.values())]
    if test in ("uC", "vC"):
        z = 3 if test == "uC" else 4
        s.pos.append(9 * s.one - 25 * s.g((z,), ()))
        bank = [g for p, g in s.extra.items() if z in p]
        s.eq.extend(total(f(a, b) for f in bank) - s.g(a, b) for a, b in diag(s.base))
        s.eq = [f for f in s.eq if any(f.values())]
    if test == "uB":
        s.pos.append(9 * s.one - 25 * u)
        s.eq.append(total(s.var(2, p, (), ()) for p in s.patterns(2) if 3 in p))
    return s


class Reflected(SevenPath):
    """Add the reflected column and partner tests."""

    def table_for(s, g):
        tbl = super().table_for(g)
        for d, (z, *_) in tuple(tbl.items()):
            bad = (
                sum(d) >= 8 or g == 7 and not d[4] and not min(d[2], d[3]) or g == 8 and sum(d) == 1
            )
            if bad:
                s.eq.append(z)
                del tbl[d]
        return tbl

    def link(s):
        super().link()

        for t in s.Y:
            for d, (c, v, w, e, h) in s.table[t].items():
                a = s.cols[t][d][0]
                M = lcm(*range(1, max(s.N[:5]) + 1))

                def norm(i):
                    m = s.N[i] - d[i]
                    return M * e[i] + (4 * (M // m) * a(i + s.width, i + s.width) if m else ZERO)

                s.pos.append(2 * M * c - 2 * total(norm(i) for i in s.I) - norm(0))

        for t in (0, 1):
            s.partnerR(t)

    def partnerR(s, t):
        for i in s.I[1:]:
            names = [b for b in s.names if b[0] in (0, i)]

            def gr(p, q):
                a, u = p
                b, v = q
                if a == b == i:
                    return s.dia[a, u, v] if (a, u, v) in s.dia else s.dia[a, v, u]
                return (s.N[i] if a == b == 0 else 1) * s.M[s.names.index(p)][s.names.index(q)]

            M = [[gr(p, q) for q in names] for p in names]
            n = len(M)

            def app(v, w):
                for k, row in enumerate(M):
                    row.append(v[k] if k < n else ZERO)
                M.append(v + [ZERO] * (len(M) - n) + [w])

            for (u, v), rows in s.pairs.items():
                if i not in (u, v):
                    continue
                y, z = (2, 3) if u == i else (3, 2)
                for q in rows:

                    def pair(p):
                        b, l = p
                        if l in (-1, 0):
                            U = [l + 1]
                        elif l == -2:
                            U = [y]
                        else:
                            g, k = l
                            a = y if b else 1
                            U = [
                                (g, m, k * a)
                                for (h, m), idx in q.cells.items()
                                if h == g and (not b or a in idx)
                            ]
                        return 2 * couple(U, q.aux[t, z, 1], q.G) - total(q.G(v, z) for v in U)

                    app([pair(p) for p in names], q.t[z - 1])
            for p in [(0, 0), (i, -2)]:
                v = [(p[0], (g, 1)) for g in s.groups[t] if s.inc[g][p[0]]]
                app([2 * total(gr(a, q) for a in v) - gr(p, q) for q in names], gr(p, p))
            keep = [a for a in range(len(M)) if a >= n or names[a][1] != -1]
            s.blocks.append(principal(M, keep))


def cases():
    for test in ("empty", "occupied", "pair", "triple", "end", "uC", "vC", "uB"):
        yield test, local(test)
    for k, m, h in REMAINING:
        tag = f"{k}{m}{h}"
        if tag in ("023", "033", "122"):
            s = Reflected(k, m, h)
            s.pos.append(2 * s.t[5] + 2 * s.t[6] - 3 * s.one)
            if tag == "033":
                s.pos.append(
                    total(row[0] for d, row in s.table[8].items() if sum(d) in (2, 7)) - s.one
                )
        else:
            s = PathBase(k, m, h)
            s.pos.append(2 * s.g((1,), ()) + 2 * s.g((2,), ()) - 3 * s.one)
        yield tag, s


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("unique_seven.json.gz"), "rt") as file:
        data = json.load(file)
    for name, s in cases():
        result = verify(s, data[name])
        print(name, len(s.ids), len(s.blocks), result)
