"""Test simultaneous sixes from and into the eleven. See SIX_MEET.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")
UNIFORM = (3, 1, (1, 1, 1), 1)


def cases():
    # 0,1,2 mark a source in R seeing none of U, b_1 or b_* respectively.
    # 3 marks a source in W. D and e count the neighbors of the source.
    for pos in [2, 1, 3, 0]:
        for c in [0, 1]:
            for D in product(range(3), repeat=3):
                if pos == 1 and D[0] != 0:
                    continue
                if list(D)[int(pos == 1) :] != sorted(D[int(pos == 1) :]):
                    continue
                e = 6 - sum(D) - c - int(pos == 3)
                if pos == 2:
                    if e != 0 or c:
                        continue
                elif pos == 3:
                    if not 0 <= e <= 2:
                        continue
                else:
                    if not 1 <= e <= 3 - (pos == 1):
                        continue
                yield pos, c, D, e


def key(case):
    pos, c, D, e = case
    return "meet" + str(pos) + str(c) + "".join(map(str, D)) + str(e)


def build(pos, c, D, e):
    # s is the second source. t is the part of its triple in R or W.
    # c refers to the companion in A. Suffixes a,m split D_i and E
    # according to contact with s or its absence.
    types = [("y0", "y1", "y2"), (), ("b0", "b1", "b2", "star")]
    sizes = {a: 1 for a in types[0] + types[2]}
    sizes.update({"x": 1, "c": 1})
    source = {"x": int(pos == 3), "c": c}
    for l, d, n in zip(("d0", "d1", "d2", "e"), (*D, e), (2, 2, 2, 3), strict=True):
        for t, k in [("a", d), ("m", n - d)]:
            if k:
                sizes[l + t] = k
                source[l + t] = int(t == "a")
    types[1] = tuple(source)
    sizes["s"] = 1
    if pos == 3:
        types[0] += ("t", "r")
        types[2] += ("s", "w")
        sizes.update(t=3, r=4, w=5)
    else:
        types[0] += ("s", "r")
        types[2] += ("t", "w")
        sizes.update(t=3 - int(pos != 0), r=6, w=6 - (3 - int(pos != 0)))
    vs = [a for ctx in types for a in ctx]
    ctx = {a: i for i, v in enumerate(types) for a in v}
    sz = [sizes[a] for a in vs]
    cls = [[vs.index(a) for a in v] for v in types]
    assert [sum(sz[i] for i in v) for v in cls] == [10, 11, 10]

    def rel(i, j):
        a, b = vs[i], vs[j]
        if ctx[a] == ctx[b]:
            return 0
        if ctx[a] > ctx[b]:
            return rel(j, i)
        if a == "s" or b == "s":
            l = b if a == "s" else a
            if l in source:
                return source[l]
            return int(l == "t" or pos == 1 and l == "b0" or pos == 2 and l == "star")
        if a[0] == "y":
            if ctx[b] == 1:
                return int(b in ("x", "c") or b[:2] == "d" + a[1])
            return int(b == "star" or b[:1] == "b" and b[1] != a[1])
        if ctx[b] == 1:
            if b == "x":
                return 0
            if a == "t" and source[b]:
                return 0
            return None
        if ctx[a] == 1:
            if b == "star":
                return int(a[0] == "e")
            if b[0] == "b":
                if a[0] == "e":
                    if pos == 1 and b == "b0" and source[a]:
                        return 0
                    if pos == 1 and b == "b0" and e == 2:
                        return 1
                    return None
                return int(a[:2] == "d" + b[1])
            if a == "x":
                return 1
            if b == "t" and source[a]:
                return 0
            return None
        # A T-neighbor of this source cannot see b_* because only
        # two members of the three D pairs would be available.
        if a == "t" and b == "star" and (pos, c, D, e) == (3, 0, (1, 1, 2), 1):
            return 0
        return None

    autos = []
    for p in permutations(range(3)):
        if pos == 1 and p[0] != 0 or tuple(D[i] for i in p) != D:
            continue

        def image(a, p=p):
            if a[0] in "dyb":
                return a[0] + str(p[int(a[1])]) + a[2:]
            return a

        g = [vs.index(image(a)) for a in vs]
        assert all(sz[i] == sz[g[i]] for i in g)
        assert all(rel(i, j) == rel(g[i], g[j]) for i in g for j in g)
        autos.append(g)
    z = Cover(sz, cls, rel, autos)
    z.build()
    return z


def splitstar(case, mode):
    assert case == UNIFORM and mode in (0, 1, 2)
    z = build(*case)
    T, A, B = z.C
    # R here denotes the group to split, either Z or its complement outside Y.
    co = A[1]
    star = B[3]
    R = T[4] if mode == 2 else T[3]
    new = []
    sz = []
    for i in z.V:
        sizes = [1, z.n[i] - 1] if i == R and mode in (1, 2) else [z.n[i]]
        for m, n in enumerate(sizes):
            assert n > 0
            new.append((i, m))
            sz.append(n)
    cls = [[i for i, (j, t) in enumerate(new) if j in g] for g in z.C]

    def rel(u, v):
        (i, a), (j, _) = sorted((new[u], new[v]))
        if i in T[3:] and j == star:
            return int(i == R and a == 0 and mode in (1, 2))
        if i == R and a == 0 and mode in (1, 2):
            if j == co or j in A[-2:]:
                return 0
            if mode == 1:
                # The only three available events are the missed members of each D pair.
                if j in A[3:8:2]:
                    return 1
                if j in B[:3]:
                    return 0
        return z.adj(i, j)

    sym = [[new.index((g[i], a)) for i, a in new] for g in z.autos]
    a = Cover(sz, cls, rel, sym)
    a.build()
    return a


def systems():
    for case in cases():
        if case == UNIFORM:
            for j in range(3):
                yield f"star{j}", splitstar(case, j)
        else:
            yield key(case), build(*case)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    seen = set()
    for name, z in systems():
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
        seen.add(name)
    assert set(certs) == seen and len(seen) == 28
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
