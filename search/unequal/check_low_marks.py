"""Audit selection of weighted root entries on the 2477-profile domain.
Give every observed cell of each ordered pair its own independent channel.
No solver, PSD construction or GHZ example is used.
Run from search/unequal as python3 -B -S check_low_marks.py.
"""

from collections import Counter
from unittest.mock import patch

import joint_low as low
import joint_screen
import joint_six
from check_low_profiles import marks as ndegs
from check_low_profiles import profiles
from unequal import Form

from projections import Pair, Projected  # isort: skip


class Symbols:
    def __init__(self):
        self.views = {}
        self.pos = []
        self.one = self.var("unit")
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
        gram[0][2] = gram[2][2] = system.var("tp", p)
        gram[1][2] = system.var("edge", p)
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


def selects(o, d, sign):
    return min(d) == 2 if sign == 1 else o[0] == 11 and d == (4, 4)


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
    mul = sign * (int(selects(o, d, sign)) - threshold)
    sums = [Counter({k: mul * w}) for k, w in zip(main, (1, 2, 2, 16, 16, 2, 2))]
    missing = set()
    for p in records:
        order, t, edge, n = p
        (oo, dd), (partner, h) = ndegs(p)
        if not selects(partner, h, sign):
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


def population(s, domain, compact=False):
    # Direct physical sum of (D-1) or (4-H) times each class count and mass.
    shape = s.context_sizes
    labels = sorted(
        {(h, d) for p in domain for o, d in ndegs(p) for h, v in enumerate(shape) if v == o[0]}
    )
    assert len(labels) == (25 if compact else 27)
    rows = []
    weights = [(1, 1, None), (-1, 4, None)]
    if compact:
        weights.extend([(-1, 5, 0), (-1, 5, 1), (-1, 11, 2)])
    for sign, k, which in weights:

        def multiplicity(h, deg, which=which, sign=sign):
            if which is not None:
                return sum(1 for v in deg if v == 2 and h == which)
            return int(selects((shape[h],), deg, sign))

        first = Counter({("unit",): -sign * k})
        n = {l: Counter() for l in labels}
        m = {l: Counter() for l in labels}
        for h, d in labels:
            a = shape[h]
            b, c = [v for y, v in enumerate(shape) if y != h]
            u = min(((a, b, c), d), ((a, c, b), d[::-1]))
            take = multiplicity(h, d)
            first[("spectral", "root", "r", *u)] += a * sign * take
            alpha = a * sign * (take - k)
            n[h, d][("spectral", "root", "r", *u)] += alpha
            m[h, d][("spectral", "root", "t", *u)] += 2 * alpha
        for p in domain:
            order, dest, _, _ = p
            a, b, c = order
            for i, A in enumerate(shape):
                if A != a:
                    continue
                for j, B in enumerate(shape):
                    if B != b or j == i:
                        continue
                    if dest and i > j:
                        continue
                    if not dest and j > 3 - i - j:
                        continue
                    (_, x), (_, y) = ndegs(p)
                    orient = (i, j, 3 - i - j)

                    def label(h, d, orient=orient):
                        u, v = sorted(set(range(3)) - {h})
                        return h, d if orient.index(u) < orient.index(v) else d[::-1]

                    l = label(i, x)
                    r = label(j if dest else i, y)
                    terms = [(l, r, "tp")]
                    if dest:
                        terms.append((r, l, "t"))
                    for chosen, target, tag in terms:
                        fac = sign * a * (b if dest else a - 1) * multiplicity(*chosen)
                        if fac:
                            n[target]["r", p] += fac
                            m[target][tag, p] += fac
        rows.append(first)
        for l in labels:
            deficit = Counter({u: 10 * w for u, w in n[l].items()})
            deficit.subtract({u: 9 * w for u, w in m[l].items()})
            rows.extend([n[l], m[l], deficit])
    assert len(rows) == len(s.pos) == (1 + 3 * len(labels)) * len(weights)
    for i, (r, z) in enumerate(zip(rows, s.pos)):
        assert {k: v for k, v in r.items() if v} == {k: v for k, v in z.items() if v}, i
    print(
        len(rows),
        "population rows",
        sum(sum(int(bool(v)) for v in r.values()) for r in rows),
        "terms",
    )


def check():
    domain = profiles()
    assert domain == joint_screen.screened(2, 4)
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
        low.weights(s)
    population(s, domain)
    labels = {
        (o, d) for p in domain for o, d in ndegs(p) if (o, d) <= ((o[0], o[2], o[1]), d[::-1])
    }
    assert set(seen) == labels and set(seen.values()) == {2}
    print(len(labels), "ordered labels up to swapping targets.", dict(products))
    del s
    data = low.domain()
    slim = Symbols()
    basis(slim, data)
    low.weights(slim, compact=True)
    low.direction_caps(slim)
    population(slim, data, compact=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
