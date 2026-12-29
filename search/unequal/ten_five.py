"""Between two tens, exclude degree five in the two-percent interval."""

import gzip
import json
from itertools import combinations_with_replacement, permutations
from pathlib import Path

from unequal import Bank, Form, View, total
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")
EXCEPTIONS = {(1, 1, 0, 1, 1, 1, 0), (0, 1, 1, 1, 1, 1, 0)}


def profiles():
    bits = (1, 2, 4)
    for masks in combinations_with_replacement(range(1, 8), 5):
        if any(sum(bool(m & i) for m in masks) < 2 for i in bits):
            continue
        if any(
            not any(m & i and not m & j for m in masks)
            for i, j in permutations(bits, 2)
        ):
            continue
        counts = tuple(masks.count(m) for m in range(1, 8))

        def relabel(p, counts=counts):
            return tuple(
                counts[sum(p[i] for i in range(3) if m & (1 << i)) - 1]
                for m in range(1, 8)
            )

        if all(relabel(p) >= counts for p in permutations(bits)):
            yield counts


def model(a, D):
    # Three marks in C. The B cells have sizes a. Only the 7-cell has known size in A.
    data = [(0, 1 << i, 1) for i in range(3)]
    data.extend((1, m, v) for m, v in enumerate(a, 1) if v)
    data.extend((2, m, None) for m in range(1, 7))
    data.append((2, 7, 1))
    s = Bank((10, 10, 11))
    r = s.one
    z = Form()
    sizes = (11, 10, 10)
    colors = range(3)
    groups = range(len(data))
    nodes = [(i, c) for i in groups for c in colors]
    by = [[i for i in groups if data[i][0] == c] for c in colors]
    p = [s.var("p", i) for i in groups]

    def contact(i, j):
        (c, m, _), (d, k, _) = data[i], data[j]
        if c == d:
            return False
        if 0 in (c, d):
            return bool(m & k)
        return False if m & k else None

    def bare(i, j):
        if i == j:
            return p[i]
        if contact(i, j) is False:
            return z
        return s.var("b", *sorted((i, j)))

    def gram(x, y):
        i, c = x
        j, d = y
        h, m, g = data[i]
        other, t, _ = data[j]
        if i == j and c != d and h not in [c, d] and g == 1:
            return z
        if c == d:
            if h == c or other == d:
                return bare(i, j)
            if contact(i, j) is True:
                return z
            if h == other == 0 and not any(
                data[q][1] & m and data[q][1] & t for q in by[c]
            ):
                return z
        elif h == c and d == other:
            return bare(i, j)
        elif h == c:
            return gram((i, d), (j, d))
        elif other == d:
            return gram((i, c), (j, c))
        return s.var("g", *sorted((x, y)))

    s.blocks = [
        [[r] + [p[i] for i, c in nodes]]
        + [[p[i]] + [gram((i, c), y) for y in nodes] for i, c in nodes]
    ]

    for c in colors:
        x, y = [d for d in colors if d != c]
        v = by[c]
        known = [i for i in v if data[i][2] is not None]
        for I in [[i] for i in known] + ([known] if len(known) > 1 else []):
            q = sum(data[i][2] for i in I)
            u = total(p[i] for i in I)
            t = total(gram((i, x), (j, y)) for i in I for j in I)
            s.pos.extend(
                [
                    (q - 1) * u - 8 * t,
                    (sizes[c] - q - 1) * (r - u) - 8 * (r - 2 * u + t),
                ]
            )
            for mass, count in [(u, q), (r - u, sizes[c] - q)]:
                delta = D * (sizes[c] * mass - count * r)
                s.pos.extend([count * r - delta, count * r + delta])

    for i in by[0]:
        for c in (1, 2):
            s.eq.append(p[i] - total(bare(i, j) for j in by[c]))
    center = by[2][-1]
    s.eq.append(p[center] - total(bare(center, j) for j in by[0]))
    # Every uncovered B event is adjacent to the center.
    s.eq.append(p[center] - total(gram((center, 0), (j, 0)) for j in by[1]))
    if a in EXCEPTIONS:
        # The first mark sees precisely x and y in B and is their only
        # common C neighbor. Impose a second, overlapping Gram matrix.
        x, y = [i for i in by[1] if data[i][1] & 1]
        view = View(s, (10, 10, 11))
        start = len(s.pos)
        # 1 is a presence flag. Allow all cells including empty ones,
        # discarding every size-dependent scalar inequality.
        pair = view.pair_block((0, 0), (), ((0, 0, 0), (1, 1, 1), (1, 1, 1)))
        del s.pos[start:]
        s.eq.append(10 * pair.r - r)
        nodes = [(x, 1), (y, 1), (0, 0), (x, 2), (y, 2), (x, 0), (y, 0)]
        ids = [[1], [2], [pair.cell(2, 3)]] + [
            pair.proj(i, c) for c in (1, 2) for i in (0, 1)
        ]
        for i in range(len(nodes)):
            for j in range(i + 1):
                s.eq.append(gram(nodes[i], nodes[j]) - pair.inner(ids[i], ids[j]))
    s.dedup()
    return s


def check(s, cert):
    c, r = residual(s, cert)
    if c + sum(map(abs, r.values())) >= 0:
        raise ValueError("bad residual")


def cases():
    for a in profiles():
        yield a, 50


def generate():
    from generate import round_dual, solve

    for a, D in cases():
        print(a, D, flush=True)
        s = model(a, D)
        cert = round_dual(s, solve(s))
        check(s, cert)
        yield cert


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        for (a, D), cert in zip(cases(), json.load(f), strict=True):
            check(model(a, D), cert)
            print("verified", a, D)
