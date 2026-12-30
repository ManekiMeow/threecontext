"""Combine the two directions of sixes into tens. See SIX_INTO_TENS.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    for k, i in product((2, 3), range(2)):
        yield f"chain{k}{i}", (k, i)
    for t in same():
        yield "same" + "-".join(map(str, t)), t


def system(*params):
    return chain(*params) if len(params) == 2 else shape(*params)


def shape(l, h, p, q):
    # A = x, Z, rest, T = Y, z, rest, B = U union V, rest.
    U = set(range(10, 14))
    V = set(range(10, 10 + h)) | set(range(14, 18 - h))
    w = 18 - h
    n = [1, 1, 1, 1, 7, 1, 1, 1, 1, 6] + [1] * (8 - h) + [2 + h]
    c = [range(5), range(5, 10), range(10, w + 1)]
    ctx = {i: y for y, v in enumerate(c) for i in v}

    def lists(C, mask, count):
        omitted = [i for i in range(10, 10 + h) if (mask >> (i - 10)) & 1]
        omitted += sorted(C - set(range(10, 10 + h)))[: count - len(omitted)]
        assert len(omitted) == count
        return [C - {i} for i in omitted] + [C] * (3 - count)

    L = lists(U, p, 3)
    R = lists(V, q, l)

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i == 0:
            return int(j in (5, 6, 7) or j >= 14)
        if i == 8:
            return int(j not in V)
        if j == 8:
            return int(1 <= i <= 3)
        if i in (4, 9) or j == 9:
            return None
        if j < 8:
            return int(R[i - 1].isdisjoint(L[j - 5]))
        if i < 4:
            return int(j in R[i - 1])
        return int(j in L[i - 5])

    autos = []
    for a, b, d in product(
        permutations(sorted(U & V)),
        permutations(sorted(U - V)),
        permutations(sorted(V - U)),
    ):
        g = list(range(10)) + list(a + b + d) + [w]
        ll = [{g[j] for j in v} for v in L]
        rr = [{g[j] for j in v} for v in R]
        if all(r in R for r in rr) and all(t in L for t in ll):
            g[1:4] = [1 + R.index(v) for v in rr]
            g[5:8] = [5 + L.index(v) for v in ll]
            if all(g[g[i]] == i for i in g):
                autos.append(g)
    return make(n, c, relation, autos)


def make(n, c, rel, autos):
    if len(autos) > 1:
        autos = [autos[0], max(autos[1:], key=lambda q: sum(q[i] != i for i in q))]
    for q in autos:
        assert all(rel(x, y) == rel(q[x], q[y]) for x in q for y in q)
    z = Cover(n, c, rel, autos)
    z.build()
    return z


def same():
    for l in (2, 3):
        for h in range(1, 5):
            seen = set()
            for p, q in product(range(1 << h), repeat=2):
                if (
                    3 - p.bit_count() > 4 - h
                    or l - q.bit_count() > 4 - h
                    or q.bit_count() > l
                    or p.bit_count() > 3
                ):
                    continue
                code = tuple(sorted((p >> i & 1, q >> i & 1) for i in range(h)))
                if code in seen:
                    continue
                seen.add(code)
                yield l, h, p, q


def chain(l, i):
    # z=b_* if i==0, else z=b_1.
    # A=x,Z,rest. T=Y,V-minus-Y,rest. B=U,W.
    # T: 5,6,7 and 8..11-i, rest 12-i
    m = 12 - i
    b = m + 1
    z = b if i else b + 3
    n = [1, 1, 1, 1, 7] + [1] * (7 - i) + [3 + i] + [1] * 4 + [6]
    c = [range(5), range(5, b), range(b, b + 5)]
    ctx = {j: y for y, v in enumerate(c) for j in v}
    V = ([5] if i else []) + list(range(8, m))

    def relation(s, t):
        s, t = sorted((s, t))
        if ctx[s] == ctx[t]:
            return 0
        if not s:
            return int(t in (5, 6, 7, b + 4))
        if t == z:
            if s < 5:
                return int(s < 4)
            return int(s not in V)
        if s == 4:
            return None
        if s < 4:
            if t < b:
                return int(t in V and (s > l or t != V[s - 1]))
            if i and s >= 2 and t != b + 4:
                return 0
            return None
        if s <= 7:
            return int(t != b + 4 and t != b + s - 5)
        return None

    autos = []
    for a, q in product(permutations(range(i, 3)), permutations(range(i, l))):
        g = list(range(len(n)))
        for j, k in enumerate(a, i):
            g[5 + j] = 5 + k
            g[b + j] = b + k
        for j, k in enumerate(q, i):
            g[1 + j] = 1 + k
            g[V[j]] = V[k]
        if all(g[g[i]] == i for i in g):
            autos.append(g)
    return make(n, c, relation, autos)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, case in cases():
        print(name)
        z = system(*case)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 39
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
