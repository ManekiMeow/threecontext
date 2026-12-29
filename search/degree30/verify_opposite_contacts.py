"""Degree and opposite-contact tests at a (7,2) event."""

import gzip
import json
from math import lcm
from pathlib import Path

from model import total
from verify_unique_seven import Reflected
from verify_nested_seven import lift, verify, ZERO, diag


class Clean(Reflected):
    def table_for(s, g):
        tbl = super().table_for(g)
        for d, (z, *_) in tuple(tbl.items()):
            if not 2 <= sum(d) <= 6:
                s.eq.append(z)
                del tbl[d]
        return tbl

    def __init__(s, tag):
        super().__init__(*map(int, tag))
        s.pos.extend(
            [
                s.one - 2 * s.t[0],
                8 * s.one - 5 * s.t[5] - 5 * s.t[6],
                2 * s.one - s.t[0] - s.t[5] - s.t[6],
            ]
        )
        for ql in s.pairs.values():
            for q in ql:
                s.pos.append(q.r - 2 * q.t[0])
                for i in [2, 3]:
                    for t in (0, 1):
                        s.pos.extend([q.ch[t, i] - 2 * q.r, 6 * q.r - q.ch[t, i]])
        for groups in s.groups:
            s.pos.append(
                3 * s.one
                - total(row[0] for g in groups for d, row in s.table[g].items() if sum(d) == 2)
            )
            s.pos.append(
                total(sum(d) * row[0] for g in groups for d, row in s.table[g].items()) - 27 * s.one
            )
        for t in (7, 8):
            for d, (c, v, w, e, h) in s.table[t].items():
                a = s.cols[t][d][0]
                M = lcm(*range(1, max(s.N[:5]) + 1))

                def norm(i):
                    m = s.N[i] - d[i]
                    return M * e[i] + (4 * (M // m) * a(i + s.width, i + s.width) if m else ZERO)

                s.pos.append(M * c - total(norm(i) for i in s.I) - norm(0))


class Match(Clean):
    def __init__(s, tag):
        name, s.extra = tag[:3], tag[3:]
        super().__init__(name)
        L = s.L
        N = s.N
        lift0 = lambda f: lift(f, s.offset)

        def cnt(p):
            return lift0(L.var(2, p, (), ()))

        A = list(L.patterns(2))
        Q = N[4]
        num = lift0(L.var(0, (3, 5), (), ()))
        if s.extra:
            k = int(s.extra[0])
            s.eq.append(num - k * s.one)
            s.eq.extend(lift0(L.extra[3, 5](a, b) - k * L.g(a, b)) for a, b in diag(L.base))
            for d, (z, *_) in s.table[10].items():
                if d[4] != Q - k:
                    s.eq.append(z)
        else:
            k = None
        for a in range(3, 6):
            dc = total(sum(d) * y[0] for d, y in s.table[a + 6].items())
            db = total(cnt(p) for p in A if a in p) + (1 + (a == 4)) * s.one
            s.pos.extend([9 * s.one - dc - db, db - 2 * s.one, 6 * s.one - db])
        alloc = {p: [] for p in A}
        for d, (z, t, *_) in s.table[7].items():
            tmp = []
            for p in A:
                if (3 in p and d[3]) or (5 in p and d[2]):
                    continue
                if (4 not in p and not d[4]) or (4 in p and d[4] > (k if k != None else Q - 2)):
                    continue
                if k != None and (3 in p or 5 in p) and d[4] > Q - k:
                    continue
                a = s.var("M", "Z", d, p)
                b = s.var("M", "T", d, p)
                s.pos.extend([a, a - b, 44 * b - 3 * a])
                tmp.append((a, b))
                alloc[p].append((a, b))
            s.eq.extend([total(a for a, b in tmp) - z, total(b for a, b in tmp) - t])
        for p in A:
            s.eq.extend(
                [
                    total(a for a, b in alloc[p]) - cnt(p),
                    total(b for a, b in alloc[p]) - lift0(L.var(2, p, (), (6,))),
                ]
            )
        s.eq = [f for f in s.eq if any(f.values())]


def cases():
    for tag in ("014", "222"):
        yield tag, Clean(tag)
    yield "024", Match("024")


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("opposite_contacts.json.gz"), "rt") as stream:
        data = json.load(stream)
    for tag, s in cases():
        print(tag, verify(s, data[tag]))
