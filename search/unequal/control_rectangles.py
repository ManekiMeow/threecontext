"""Exact physical-label tests of the reverse-degree rectangle identities."""

from collections import Counter
from itertools import product

import joint_rectangles as rect
from control import assignment, asymmetric_h33, h33, observe, psd_rank, refined_h33
from unequal import build


def draws(data, group, cross):
    """Enumerate triples in the supplied known solutions, without using pair averages."""
    e, g = data.E, data.G
    den = g[-1][-1]
    for order in group:
        a, b, c = (data.C[k] for k in order)
        for i in a:
            d = len(e[i].intersection(b)), len(e[i].intersection(c))
            for z, w in product(e[i].intersection(b), e[i].intersection(c if cross else b)):
                if z == w:
                    continue
                assert w not in e[z]
                marks = {"count": den}
                for label, h in zip("izw", (i, z, w), strict=True):
                    marks[label] = 10 * den - 90 * g[h][h]
                counts = []
                terminals = []
                for side in (b, c, a) if cross else (b, a, c):
                    hist = Counter(int(z in e[j]) + 2 * int(w in e[j]) for j in side)
                    counts.append(tuple(hist[k] for k in (1, 2, 3)))
                for side in (a,) if cross else (a, c):
                    hist = Counter(int(z in e[j]) + 2 * int(w in e[j]) for j in side if j != i)
                    terminals.extend(hist[k] for k in (1, 2, 3))
                yield d, tuple(counts), marks, terminals


def expected(draws, which):
    keys = sorted({d for d, *_ in draws})
    n = len(keys) + len(draws[0][-1])
    out = [[0] * n for _ in range(n)]
    for d, _, marks, terminals in draws:
        v = [int(k == d) for k in keys] + terminals
        for i, x in enumerate(v):
            for j, y in enumerate(v):
                out[i][j] += x * y * marks[which]
    psd_rank(out)
    return out


def check(sizes, gram):
    named, orders, rec = observe(sizes, gram)
    data = named.data
    s = build(sizes, rec)
    values, _ = assignment(named, orders, s)
    base = dict(s.ids)
    den = data.G[-1][-1] * len(s.aut)
    samples = {
        (o, cross): list(draws(data, group, cross))
        for o, group in orders.items()
        for cross in (0, 1)
    }

    def ev(row):
        return sum(values[j] * c for j, c in row.items())

    for mode in ("counts", "tip", "deficit"):
        s.eq, s.blocks, s.pos = [], [], []
        rect.apply(s, mode)
        blocks = iter(s.blocks)
        for o in s.views:
            for cross in (0, 1):
                if mode == "tip":
                    marks = ["z"]
                elif cross and o[1] > o[2]:
                    continue
                elif mode == "counts":
                    marks = ["count"]
                else:
                    marks = ["count", "i", "z"]
                    if cross and o[1] != o[2]:
                        marks.append("w")
                for mark in marks:
                    matrix = [[ev(row) * den for row in line] for line in next(blocks)]
                    target = expected(samples[o, cross], mark)
                    assert matrix == [[x * values[0] for x in line] for line in target]
        assert next(blocks, None) is None
        assert s.ids == base and not s.eq and not s.pos
    print(sizes, "deficit PSDs", len(s.blocks))
    for both in (False, True):
        s.eq, s.blocks, s.pos, s.ids = [], [], [], dict(base)
        rect.split(s, cuts=None if both else (4,), both=both, weights=("z", "i", "count"))
        terms = Counter()
        for (o, cross), rows in samples.items():
            for d, n, marks, _ in rows:
                k = d if both else int(d[cross] >= 4)
                for which, mass in marks.items():
                    terms[which, o, cross, n, k] += mass
        for key, idx in s.ids.items():
            if idx < len(base):
                continue
            assert key[0] == "rect"
            _, _, _, (a, b, c), cross, _, _ = key
            div = den * a * b * (c if cross else b - 1)
            num = values[0] * terms[key[2:]]
            assert 0 <= num <= 10 * values[0] * div and num % div == 0
            values[idx] = num // div
        for r in s.eq:
            assert ev(r) == 0, (sizes, ev(r))
        for r in s.pos:
            assert ev(r) >= 0
        print(
            sizes,
            "both",
            both,
            "extra vars",
            len(s.ids) - len(base),
            "eq",
            len(s.eq),
            "pos",
            len(s.pos),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
