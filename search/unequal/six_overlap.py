"""Two sixes with two shared neighbors in the opposite ten. See SIX_OVERLAP.md."""

import argparse
import gzip
import json
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify
from six_triples import remaining

FILE = Path(__file__).with_suffix(".json.gz")

# Root pairs already excluded without splitting the rest of A.
DIRECT = {
    "tw201_01",
    "tw201_02",
    "tw201_2",
    "tw201_23",
    "tw202_02",
    "tw202_2",
    "tw22_2",
}
# These four cases require a second split by the contacts of t1.
DEEP = {"tw202_23", "tw223_23"}
POPS = {(2, 1, 2, 5), (2, 2, 2, 4)}


def syms():
    for s, t, r in product(range(2), repeat=3):
        yield s, (t, 1 - t, r + 2, 3 - r)


def allpairs():
    # Omit two among the four positions or one of the last pair.
    masks = sorted([*combinations(range(4), 2), (2,), (3,)])
    for a, b in product(masks, repeat=2):
        pair = (a, b)
        if all(pair <= trans(pair, p, s) for s, p in syms()):
            yield pair


def trans(pair, p, s):
    return tuple(tuple(sorted(p[k] for k in pair[i ^ s])) for i in range(2))


def model(pair):
    # A x0,x1,8. T y0,y1,t0,t1,6. B 4,a,b,5
    n = [1, 1, 8] + [1] * 4 + [6] + [1] * 6 + [5]
    c = [range(3), range(3, 8), range(8, 15)]
    ctx = {i: p for p, g in enumerate(c) for i in g}

    def rel(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 2:
            if j < 8:
                return int(j in (3, 4, 5 + i))
            return int(j in (13 - i, 14))
        if 3 <= i <= 6:
            if i < 5:
                return int(j < 12 and i - 3 != j - 8)
            return int(j == 12 + i - 5 or j < 12 and j - 8 not in pair[i - 5])
        return None

    autos = []
    for s, p in syms():
        if trans(pair, p, s) != pair:
            continue
        g = list(range(15))
        for start in [0, 5, 12]:
            g[start : start + 2] = [start + s, start + 1 - s]
        g[3:5] = [3 + p[0], 3 + p[1]]
        g[8:12] = [8 + h for h in p]
        assert all(rel(i, j) == rel(g[i], g[j]) for i in g for j in g)
        autos.append(g)
    y = Cover(n, c, rel, autos)
    y.build()
    y.pos.append(37 * y.one - 200 * (y.p(0) + y.p(1)))
    y.pos.append(25 * (y.p(0) + y.p(1)) - 3 * y.one)
    y.dedup()
    return y


def keypair(pair):
    return "tw2" + "_".join("".join(map(str, m)) for m in pair)


@lru_cache(None)
def options():
    a = {}
    for s, c, o in remaining():
        for p in permutations(range(3)):
            i, j, t = p
            if s[i].bit_count() != 2 or s[j].bit_count() != 2:
                continue
            singleton = s[i] & s[j]
            if singleton.bit_count() != 1:
                continue
            y = [s[i] ^ singleton, s[j] ^ singleton] + [
                1 << e for e in range(5) if not (s[i] | s[j]) >> e & 1
            ]
            role = (1 << i) | (1 << j)
            if role not in c or singleton not in o[role]:
                continue
            for z in [y, y[:2] + y[2:][::-1]]:
                key = tuple(n for n, bit in enumerate(z) if s[t] & bit)
                a.setdefault(key, set()).add(
                    tuple(
                        sum(
                            n
                            for m, n in c.items()
                            if ((m >> i) & 1) + 2 * ((m >> j) & 1) == b
                        )
                        for b in (3, 1, 2, 0)
                    )
                )
    return a


def split(pair, numbers):
    old = model(pair)
    sub = [
        (i, r if i == 2 else 1)
        for i in range(15)
        for r in (range(4) if i == 2 else [1])
        if i != 2 or numbers[r] > 2 * int(r == 3)
    ]
    N = [old.n[i] if i != 2 else numbers[r] - 2 * int(r == 3) for i, r in sub]
    cc = [[i for i, (l, r) in enumerate(sub) if l in g] for g in old.C]

    def rel(i, j):
        (u, m), (v, _) = sorted((sub[i], sub[j]))
        if u == 2:
            if v in (3, 4):
                return m >> (v - 3) & 1
            if 8 <= v < 12:
                if any(m >> k & 1 and old.adj(3 + k, v) == 1 for k in (0, 1)):
                    return 0
                if m in [1, 2]:
                    return int(v == 7 + m)
        return old.adj(u, v)

    sym = []
    for p in old.autos:
        swap = p[3] == 4
        if swap and numbers[1] != numbers[2]:
            continue
        q = [
            sub.index((p[i], 3 - r if i == 2 and r in [1, 2] and swap else r))
            for i, r in sub
        ]
        assert all(rel(i, j) == rel(q[i], q[j]) for i in q for j in q)
        sym.append(q)
    z = Cover(N, cc, rel, sym)
    z.build()
    z.pos.append(37 * z.one - 200 * (z.p(0) + z.p(1)))
    z.pos.append(25 * (z.p(0) + z.p(1)) - 3 * z.one)
    if numbers[1] == numbers[2] == 1:
        z.pos.append(37 * z.one - 200 * (z.p(cc[1][0]) + z.p(cc[1][1])))
    z.dedup()
    return z


def refine(pair, pops, k):
    n, x, y, e = pops
    assert n == 2 and k >= 2 and k <= e - max(3 - x, 3 - y) and pair[1] == (2, 3)
    old = split(pair, (e, x, y, n))
    # A x0,x1,E-K,K,s0,s1, T y0 y1 t0 t1 rest, B 0..3 a b rest
    ns = [1, 1, e - k, k, x, y] + old.n[5:]
    cc = [range(6), range(6, 11), range(11, 18)]
    oldidx = [0, 1, 2] + list(range(2, 17))

    def rel(i, j):
        i, j = sorted((i, j))
        if i in (2, 3, 4, 5):
            if j == 9:
                return int(i == 3)
            if i == 3 and j in [11, 12, 16]:
                return 0
            if i == 2 and j in [11, 12] and (x, y)[j - 11] + e - k == 3:
                return 1
            if i in (4, 5) and j == 8 and i - 4 not in pair[0]:
                return 0
        return old.adj(oldidx[i], oldidx[j])

    autos = []
    for p in old.autos:
        if p[0] != 0:
            continue
        g = [oldidx.index(p[i]) for i in oldidx]
        g[3] = 3
        assert all(rel(i, j) == rel(g[i], g[j]) for i, j in product(g, repeat=2))
        autos.append(g)
    z = Cover(ns, cc, rel, autos)
    z.build()
    z.pos.append(37 * z.one - 200 * (z.p(0) + z.p(1)))
    z.pos.append(25 * (z.p(0) + z.p(1)) - 3 * z.one)
    z.dedup()
    return z


def both(h):
    pair = ((2, 3), (2, 3))
    # If k=2 for both roots, two pairs in E with intersection h.
    # A x0,x1 E00,E01,E10,E11,s0,s1 T y0 y1 t0 t1 rest B 0..3 a b rest
    old = split(pair, (4, 2, 2, 2))
    t = [h, 2 - h, 2 - h, h]
    L = [i for i in range(4) if t[i]]
    ns = [1, 1] + [t[i] for i in L] + old.n[3:]
    b = len(L) + 2
    cc = [range(b + 2), range(b + 2, b + 7), range(b + 7, b + 14)]
    oldidx = [0, 1] + [2] * len(L) + list(range(3, 17))

    def rel(i, j):
        i, j = sorted((i, j))
        if i in (b, b + 1) and j in (b + 4, b + 5):
            return 0
        if 2 <= i < b:
            v = L[i - 2]
            if j in (b + 4, b + 5):
                return v >> (j - b - 4) & 1
            if j in (b + 7, b + 8):
                if v:
                    return 0
                if h == 1:
                    return 1
            if j in (b + 11, b + 12) and v >> (j - b - 11) & 1:
                return 0
        return old.adj(oldidx[i], oldidx[j])

    autos = []
    for p in old.autos:
        g = [oldidx.index(p[i]) for i in oldidx]
        for j, r in enumerate(L):
            v = 3 - r if r in (1, 2) and p[0] == 1 else r
            g[j + 2] = L.index(v) + 2
        assert all(rel(i, j) == rel(g[i], g[j]) for i, j in product(g, repeat=2))
        autos.append(g)
    z = Cover(ns, cc, rel, autos)
    z.build()
    z.pos.append(37 * z.one - 200 * (z.p(0) + z.p(1)))
    z.pos.append(25 * (z.p(0) + z.p(1)) - 3 * z.one)
    if h == 2:
        z.pos.append(37 * z.one - 200 * (z.p(b + 4) + z.p(b + 5)))
    z.dedup()
    return z


def private(x, k, d):
    pair = ((0, 2), (2, 3))
    old = refine(pair, (2, x, 2, 6 - x), k)
    i0 = [0, 1, 2, 3] + [4] * (1 + (0 < d < x)) + list(range(5, 18))
    ns = old.n[:4] + [v for v in (d, x - d) if v] + old.n[5:]
    cc = [[i for i, h in enumerate(i0) if h in g] for g in old.C]

    def rel(i, j):
        i, j = sorted((i, j))
        if i0[i] == 4:
            hit = int(i == 4 and d > 0)
            if i0[j] == 8:
                return hit
            if i0[j] == 15:
                return 1 - hit
        return old.adj(i0[i], i0[j])

    z = Cover(ns, cc, rel, [list(range(len(ns)))])
    z.build()
    z.pos.append(37 * z.one - 200 * (z.p(0) + z.p(1)))
    z.pos.append(25 * (z.p(0) + z.p(1)) - 3 * z.one)
    z.dedup()
    return z


def last(x, u):
    # first private class misses t0. D size 4-x, u of them see t0
    assert 1 <= u <= 3 - x
    old = private(x, 2, 0)
    i0 = [0, 1, 2] + list(range(2, 18))
    ns = [1, 1, u, 4 - x - u] + old.n[3:]
    cc = [[i for i, h in enumerate(i0) if h in g] for g in old.C]

    def rel(i, j):
        i, j = sorted((i, j))
        if i0[i] == 2:
            if i0[j] == 8:
                return int(i == 2)
            if i == 2 and i0[j] in (12, 14, 15):
                return 0
            if i == 2 and i0[j] == 11 and u == 1:
                return 1
            if i == 3 and i0[j] == 12 and u == 3 - x:
                return 1
        return old.adj(i0[i], i0[j])

    z = Cover(ns, cc, rel, [list(range(len(ns)))])
    z.build()
    z.pos.append(37 * z.one - 200 * (z.p(0) + z.p(1)))
    z.pos.append(25 * (z.p(0) + z.p(1)) - 3 * z.one)
    z.dedup()
    return z


def refinements(pair, pops, k):
    if k == 2 and pair == ((2, 3), (2, 3)) and pops == (2, 2, 2, 4):
        # The k=3 test covers either endpoint by exchanging the roots.
        yield from (("both", h) for h in (1, 2))
    elif k == 2 and pair == ((0, 2), (2, 3)):
        for d in range(pops[1] + 1):
            if pops[1] == 1 and d == 0:
                yield from (("last", u) for u in (1, 2))
            else:
                yield "private", d
    else:
        yield k


def splits(pair):
    for pops in sorted(options()[pair[0]] & options()[pair[1]]):
        if pops[1] > pops[2] and any(
            p[0] and trans(pair, p, s) == pair for s, p in syms()
        ):
            continue
        yield pops


def cases():
    for pair in allpairs():
        name = keypair(pair)
        if name in DIRECT:
            yield pair, None, None
            continue
        for pops in splits(pair):
            ks = (2, 3) if name in DEEP and pops in POPS else (None,)
            for base in ks:
                for k in refinements(pair, pops, base):
                    yield pair, pops, k


def key(pair, pops, k):
    if isinstance(k, tuple):
        if k[0] == "last":
            return "dtw1" + str(k[1])
        if k[0] == "both":
            return "btw" + str(k[1])
        return f"ptw{pops[1]}2{k[1]}"
    name = keypair(pair)
    if pops is not None:
        name += "_" + "".join(map(str, pops))
    if k is not None:
        name = "k" + name + str(k)
    return name


def build(pair, pops, k):
    if isinstance(k, tuple):
        if k[0] == "last":
            return last(1, k[1])
        if k[0] == "both":
            return both(k[1])
        return private(pops[1], 2, k[1])
    if pops is None:
        return model(pair)
    if k is not None:
        return refine(pair, pops, k)
    n, x, y, e = pops
    return split(pair, (e, x, y, n))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for case in cases():
        name = key(*case)
        z = build(*case)
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 71 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
