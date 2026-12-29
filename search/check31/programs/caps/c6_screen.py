"""C6, exclusion of types: which types of the unscreened catalogue are removed by joint_screen.direct / valid at degrees 3..hi,
and is every removal justified by the own supply enumeration (sum of the caps of a context must reach 10)?"""
import sys
from collections import Counter
from fractions import Fraction as Q
sys.dont_write_bytecode = True
R = "../../../unequal"
sys.path.insert(0, R)
from c6_supply import group_bound
import joint_screen as js
from joint_catalog import records, marks
def cap1(o, d):                       # C1 + C2 + C3, table printed by c123_table.py
    a, b, c = o
    W = {(3, 5): Q(200, 189), (5, 3): Q(200, 189), (4, 5): Q(40, 39), (5, 4): Q(40, 39), (5, 5): Q(20, 27)}
    if (b, c) == (10, 10): t = W.get(d, Q(10, 9))
    else:
        e = d if b == 10 else d[::-1]
        t = {(5, 3): Q(200, 189), (5, 4): Q(200, 189), (5, 5): Q(40, 39)}.get(e, Q(10, 9))
    if 3 in d: t = min(t, Q(71, 64))
    if a == 11 and 5 in d: t = min(t, Q(1013, 1000) if 4 in d else Q(132, 125))
    return t
def prune(rows):                      # every degree class needs a partner of each of the three kinds in both orders
    while True:
        have = {(next(marks(r)), r[1] + int(r[2])) for r in rows}
        ok = lambda o, d: all(((q, e), k) in have for q, e in ((o, d), ((o[0], o[2], o[1]), d[::-1])) for k in range(3))
        new = {r for r in rows if all(ok(o, d) for o, d in marks(r))}
        if new == rows: return rows
        rows = new
for lo, hi in ((3, 4), (3, 5)):
    raw = records((10, 10, 11), lo, hi); why = Counter(); keep = set()
    for r in raw:
        o, dest, edge, n = r
        xy = list(marks(r)); tot = [Q(0)] * 3; bad = None
        for x, (k, d) in zip((0, dest), xy): tot[x] += cap1(k, d)
        if dest == 0 and o[0] == 10 and sum(cap1(k, d) for k, d in xy) < Q(10, 9): bad = "two events of a ten below 1/9"
        for x, bits, cnt in js.groups(r):
            g = group_bound(r, x, bits, cnt, lo, hi)
            if None in g: bad = "not enough different lists"; break
            tot[x] += min([Q(10 * cnt, 9)] + g)
        if not bad and min(tot) < 10: bad = "context mass below 1"
        if bad: why[bad] += 1
        else: keep.add(r)
    keep = prune(keep)
    print("degrees", lo, hi, "raw", len(raw), "removed by own conditions", dict(why), "left", len(keep), "same set as joint_screen.screened:", keep == js.screened(lo, hi))
    assert keep == js.screened(lo, hi)
