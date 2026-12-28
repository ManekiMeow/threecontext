"""Physical triple Grams for joint_rectangle_cov.py, using integer arithmetic."""

from collections import Counter
from itertools import permutations, product

import joint_rectangle_cov
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_full import instance


def physical(data, o):
    for order in permutations(range(3)):
        if tuple(data.sizes[j] for j in order) == o:
            yield tuple(set(data.C[j]) for j in order)


def samples(data, o, cross):
    e, g = data.E, data.G
    den = g[-1][-1]
    for a, b, c in physical(data, o):
        for i in a:
            d = len(e[i] & b), len(e[i] & c)
            for z, w in product(e[i] & b, e[i] & (c if cross else b)):
                if z == w:
                    continue
                mass = (10 * g[z][z], 10 * g[w][w])
                edges = (10 * g[i][z], 10 * g[i][w])
                counts = []
                for side in (a,) if cross else (a, c):
                    hist = Counter(int(z in e[j]) + 2 * int(w in e[j]) for j in side - {i})
                    counts.append([hist[k] * den for k in (1, 2, 3)])
                yield d, (den, 10 * g[i][i]), mass, edges, counts


def direct(data, o, cross, mode):
    rows = list(samples(data, o, cross))
    degrees = sorted({d for d, *_ in rows})
    blocks = [[]] if cross else [[], []]
    for d, lead, mass, edges, counts in rows:
        pairs = []
        if mode != "overlap":
            pairs.append(mass)
        if mode != "mass":
            pairs.append(edges)
        if cross:
            vec = [x * int(d == k) for k in degrees for x in (*lead, *sum(pairs, ()))]
            blocks[0].append(vec + counts[0])
        else:
            even = [x * int(k == d) for k in degrees for x in (*lead, *map(sum, pairs))]
            odd = [(x - y) * int(k == d) for k in degrees for x, y in pairs]
            for x, y, t in counts:
                even.extend((x + y, t))
                odd.append(x - y)
            blocks[0].append(even)
            blocks[1].append(odd)
    for vectors in blocks:
        cols = list(zip(*vectors, strict=True))
        matrix = [[sum(x * y for x, y in zip(v, w, strict=True)) for w in cols] for v in cols]
        psd_rank(matrix)
        yield matrix


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    den = data.G[-1][-1] ** 2 * len(s.aut)
    old = len(s.ids)
    for mode in ("mass", "overlap", "joint"):
        s.blocks = []
        joint_rectangle_cov.apply(s, mode)
        for label, idx in s.ids.items():
            if idx < old:
                continue
            assert mode == "joint"
            tag, o, d = label
            assert tag == "rect_mix"
            raw = 0
            e, g = data.E, data.G
            for a, b, c in physical(data, o):
                for i in a:
                    if d == (len(e[i] & b), len(e[i] & c)):
                        raw += 100 * sum(g[i][z] * g[z][z] for z in e[i] & b)
            assert values[0] * raw % (den * o[0]) == 0
            values[idx] = values[0] * raw // (den * o[0])
            assert abs(values[idx]) <= 10 * values[0]

        def ev(form):
            return sum(c * values[j] for j, c in form.items())

        blocks = iter(s.blocks)
        for o in s.views:
            for cross in (0, 1):
                if cross and o[1] > o[2]:
                    continue
                for expected in direct(data, o, cross, mode):
                    actual = [[ev(f) * den for f in row] for row in next(blocks)]
                    assert actual == [[values[0] * v for v in row] for row in expected], (
                        sizes,
                        o,
                        cross,
                        mode,
                    )
        assert next(blocks, None) is None
        print(sizes, mode, "extra vars", len(s.ids) - old, "PSD", len(s.blocks), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
