"""Audit selection of weighted root entries on the 4022-profile domain.
Give every observed cell of each ordered pair its own independent channel.
No solver, PSD construction or GHZ example is used.
Run from search/unequal as PYTHONPATH=$PWD python3 -B -S <script>.
"""

from collections import Counter
from unittest.mock import patch

import joint_six
from check_six_preconditions import direct, ndegs
from unequal import Form

from projections import Pair, Projected  # isort: skip


class Symbols:
    def __init__(self):
        self.views = {}
        self.context_sizes = (10, 10, 11)

    def var(self, *parts):
        return Form({parts: 1})


def basis(system, records):
    # No identifications except those enforced by the production root / t² accessors.
    for p in records:
        o, t, edge, n = p
        cells = [(x, b) for x in range(3) for b in range(1, 4) if n[x][b - 1]]
        proj = [(0, x, b) for x, b in cells if b & 1 and x not in (0, t)]
        gram = [[None] * (3 + len(cells) + len(proj)) for _ in range(3 + len(cells) + len(proj))]
        gram[1][1] = system.var("t", p)
        gram[0][2] = system.var("tp", p)
        for k, key in enumerate(cells, 3):
            gram[0][k] = system.var("m", p, key)
        table = {pkey: k for k, pkey in enumerate(proj, 3 + len(cells))}
        for (_, x, b), k in table.items():
            for j in table.values():
                gram[j][k] = system.var("z", p, (x, b)) if j == k else Form()
        if o not in system.views:
            v = system.views[o] = Projected()
            v.bank = system
            v.context_sizes = o
        r = Pair(n, (0, t), ((0, 1),) if edge else (), system.var("r", p), gram, cells, table)
        system.views[o].pairs[p] = r


def independent(o, d, records, sign, threshold):
    a, b, c = o
    le, ri = (o, d), ((a, c, b), d[::-1])
    first = min(le, ri)
    main = [
        ("spectral", "root", "r", *first),
        ("spectral", "root", "t", *first),
        ("joint", "half_second", first),
        ("spectral", "root", "m", *le),
        ("spectral", "root", "m", *ri),
        ("spectral", "root", "w", *le),
        ("spectral", "root", "w", *ri),
    ]
    mul = sign * (int(6 in d) - threshold)
    sums = [Counter({k: mul * w}) for k, w in zip(main, (1, 2, 2, 16, 16, 2, 2))]
    missing = set()
    for p in records:
        order, t, edge, n = p
        (oo, dd), (_, h) = ndegs(p)
        if 6 not in h:
            continue
        # Same-side partner represented only once. Across sides use both
        # (A,B,C) and (A,C,B) and handle a repeated B,C size literally.
        for side in (1, 2) if t else (0,):
            if (oo, dd) != (ri if side == 2 else le):
                continue
            fac = sign * (o[side] - int(side == 0))
            sums[0]["r", p] += fac
            sums[1]["t", p] += fac
            if edge:
                sq = ("wedge_second", order, dd, h)
            else:
                key = (order, n)
                if side == 0:
                    key = min(key, ((a, c, b), (n[0], n[2], n[1])))
                sq = ("pair_t2", t, *key)
            sums[2][sq] += fac
            for y in (1, 2):
                k = y if side != 2 else 3 - y
                if side == y:
                    missing.add(4 + y)
                    if edge:
                        sums[2 + y]["tp", p] += fac
                for bit in (1, 3):
                    if n[k][bit - 1]:
                        sums[2 + y]["m", p, (k, bit)] += fac
                        sums[4 + y]["z", p, (k, bit)] += fac
    return [None if i in missing else {k: n for k, n in z.items() if n} for i, z in enumerate(sums)]


def check():
    raw = direct.profiles(6)
    domain = {p for p in raw if not all(o[0] == 11 and 6 in d for o, d in ndegs(p))}
    assert domain == joint_six.profiles()
    s = Symbols()
    basis(s, domain)
    products = Counter()
    seen = Counter()

    def compare(system, o, d, computed):
        sign, k = ((1, 1), (-1, 4))[seen[o, d]]
        seen[o, d] += 1
        exact = independent(o, d, domain, sign, k)
        for j, (row, target) in enumerate(zip(computed, exact, strict=True)):
            if target is None:
                assert row is None
                products["omitted"] += 1
                continue
            assert row is not None
            assert {k: n for k, n in row.items() if n} == target, (o, d, sign, k, j)
            products["compared"] += 1
            products["terms"] += len(target)

    with patch.object(joint_six.joint_five_marks, "_positive", compare):
        joint_six.root_weights(s)
    labels = {
        (o, d) for p in domain for o, d in ndegs(p) if (o, d) <= ((o[0], o[2], o[1]), d[::-1])
    }
    assert set(seen) == labels and set(seen.values()) == {2}
    print(len(labels), "ordered labels up to swapping targets.", dict(products))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
