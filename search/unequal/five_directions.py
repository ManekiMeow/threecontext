"""At most five low directions in one ten at (10,10,11). See FIVE_DIRECTIONS.md."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

from mixed_low import proj
from seven_shadow import Bank, Form, Model, total, verify

FILE = Path(__file__).with_suffix(".json.gz")
REST = 14  # projection on the span of C minus x


def marked_row(a, n=10):
    # C = x, y, R. The ten or eleven opposite has two marked vertices
    # and three groups by the nonempty list on the other marked pair.
    groups = [range(3), range(3, 8), range(8, 13)]
    side = [0] * 3 + [1] * 5 + [2] * 5
    labels = ["x", a, None] + ["1", "2", 1, 2, 3] * 2
    sizes = [1, 1, n - 2] + [1, 1, 19 - n, 19 - n, 19 - n] * 2

    def edge(i, j):
        i, j = sorted((i, j))
        u, v = side[i], side[j]
        x, y = labels[i], labels[j]
        if u == v:
            return 0
        if not u:
            if x is None:
                return None
            if x == "x":
                return int(isinstance(y, str))
            if isinstance(y, str):
                return int(bool(x[v - 1] & int(y)))
            return 0 if y & x[2 - v] else None
        if isinstance(x, str):
            if isinstance(y, str):
                return 0
            return int(bool(int(x) & y))
        if isinstance(y, str):
            return int(bool(x & int(y)))
        return None

    acts, autos = [], []
    for f, g, h in product(range(2), repeat=3):

        def flip(i, switch):
            return 3 - i if switch and i in (1, 2) else i

        dest = [0, 2, 1] if h else [0, 1, 2]
        perm = [0, 1, 2]
        for c, x in zip(side[3:], labels[3:], strict=True):
            if isinstance(x, str):
                y = str(flip(int(x), f if c == 1 else g))
            else:
                y = flip(x, f if c == 2 else g)
            perm.append(next(j for j in groups[dest[c]] if labels[j] == y))
        acts.append(perm)
        if all(edge(i, j) == edge(perm[i], perm[j]) for i in range(13) for j in range(13)):
            autos.append(perm)
    o = Model(sizes, groups, edge, autos)
    o.build()
    return o, acts


def averaged(n=10):
    assert n in (10, 11)
    s = Bank((10, 10, 11))
    eq = {}
    scale, X = Form(), Form()
    patterns = [(0, 0), (1, 0), (1, 1)]
    if n == 11:
        patterns.append((3, 1))
    for a in patterns:
        o, acts = marked_row(a, n)

        def convert(q, a=a):
            return total(v * s.var(a, j) for j, v in q.items())

        s.eq.extend(convert(q) for q in o.eq)
        s.pos.append(convert(o.one))
        s.pos.extend(convert(q) for q in o.pos)
        s.blocks.extend([[[convert(q) for q in r] for r in k] for k in o.blocks])
        scale = scale + convert(o.one)
        X = X + convert(o.p(0))

        # Fixed vectors independent of y. A pair (i,h) is group i
        # projected on group h, with (i,i) being the original vector.
        K = [0] + list(range(3, 13))
        fixed = []
        for i in K:
            fixed.append((i, i))
            fixed.extend((i, h) for h in o.N[i] if h in K)
            if i >= 3:
                fixed.append((i, REST))

        def v(i, h, o=o):
            if h == REST:
                return [(i, k) for k in (1, 2) if o.adj(i, k) != 0]
            if h != i and o.adj(i, h) == 0:
                return []
            return [(i, h)]

        def dot(t, x, o=o):
            return total(o.gram(z, y) for z in t for y in x)

        def rename(u, p):
            i, h = u
            return p[i], p[h] if h != REST else REST

        seen = set()
        for g in fixed:
            for h in K:
                pair = min((rename(g, p), p[h]) for p in acts)
                if pair in seen:
                    continue
                seen.add(pair)
                q, z = Form(), Form()
                for p in acts:
                    i = p[h]
                    w = v(*rename(g, p))
                    if h == 0:
                        q = q + (n - 1) * dot([(1, 1)], w) - dot([(1, 1), (2, 2)], w)
                    else:
                        q = q + (n - 1) * dot(v(1, i), w) - dot(v(1, i) + v(2, i), w)
                        z = z + (n - 1) * dot(v(i, 1), w) - dot(v(i, REST), w)
                key = "from", pair
                eq[key] = eq.get(key, Form()) + convert(q)
                if h != 0:
                    key = "onto", pair
                    eq[key] = eq.get(key, Form()) + convert(z)
    s.eq.append(scale - s.one)
    s.eq.extend(eq.values())
    if n == 10:
        s.pos.append(225 * X - 16 * s.one)
    else:
        s.pos.append(125 * X - 9 * s.one)
    s.dedup()
    return s


def opposite(m):
    def share(a, b):
        return any(
            a & (1 << i) and b & (1 << j) and m & (1 << (2 * i + j))
            for i in range(2)
            for j in range(2)
        )

    C = ["y", "z"] + [(a, b) for a in (0, 1, 2) for b in (0, 1, 2) if not share(a, b)]
    A = ["a1", "a2"] + list(range(4))
    B = ["b1", "b2"] + list(range(4))
    labels = C + A + B
    ctx = [0] * len(C) + [1] * 6 + [2] * 6
    groups = [[i for i in range(len(labels)) if ctx[i] == j] for j in range(3)]

    def edge(i, j):
        i, j = sorted((i, j))
        a, b = ctx[i], ctx[j]
        v, w = labels[i], labels[j]
        if a == b:
            return 0
        if a == 0:
            if v == "y":
                if b == 1:
                    return int(isinstance(w, str))
                return int(not share(3, int(w[1])) if isinstance(w, str) else w == 0)
            if v == "z":
                if b == 2:
                    return int(isinstance(w, str))
                return int(not share(int(w[1]), 3) if isinstance(w, str) else w == 0)
            if isinstance(w, str):
                return int(bool(v[b - 1] & int(w[1])))
            return 0 if v[2 - b] & w else None
        if isinstance(v, str):
            if isinstance(w, str):
                return int(share(int(v[1]), int(w[1])))
            return int(bool(int(v[1]) & w))
        if isinstance(w, str):
            return int(bool(int(w[1]) & v))
        return None

    sizes = [1 if isinstance(t, str) else None for t in labels]
    o = proj(groups, sizes, edge, widths=(10, 11, 11))
    p = [o.var("p", i) for i in (0, 1)]
    for t in p:
        o.pos.append(2209 * o.one - 23425 * t)
    o.pos.append(75 * (3 * p[0] + p[1]) - 28 * o.one)
    return o


def tests():
    yield "both", averaged()
    yield "eleven", averaged(11)
    for m in (1, 3, 5, 7, 9, 15):
        yield str(m), opposite(m)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, o in tests():
        print(name, len(o.ids), max(map(len, o.blocks)))
        if generate:
            import joint_solve as js

            dual = js.solve(o, {}, eps=1e-8, shift=True, method="faer", reg=1e-6, maxiter=40)
            js.polish(o, {}, dual)
            data[name] = js.round_dual(o, dual, 10**11, target=False)
        verify(o, data[name])
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    main()
