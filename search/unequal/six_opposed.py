"""Two opposite sixes across the tens must be adjacent. See SIX_OPPOSED.md."""

import argparse
import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    yield "full", True, 0, 0
    for i, j in combinations_with_replacement(range(1, 4), 2):
        yield f"triples-{i}{j}", False, i, j


def system(full, i, j):
    # T = p, q, r, u, rest. A = x, common, a_p, a_q, then six more rows.
    # B = b, common, b_p, b_q, then six more columns.
    # For triple lists split the last six by incidence with r (A) or u (B).
    assert (full, i, j) in [c[1:] for c in cases()]
    half = 5 if full else 6
    a, b = 5, 5 + half
    n = [1, 1, 1, 1, 7]
    for size in i, j:
        n += [1] * 4 + ([6] if full else [size, 6 - size])
    c = [range(5), range(a, b), range(b, b + half)]
    ctx = {k: y for y, v in enumerate(c) for k in v}

    def relation(h, k):
        h, k = sorted((h, k))
        if ctx[h] == ctx[k]:
            return 0
        if h < a:
            # From B exchange p,q and r,u and the two private indices.
            side = k >= b
            v = k - (b if side else a)
            if side and v in (2, 3):
                v = 5 - v
            if h == int(side):
                return int(v in (0, 1, 2))
            if h == 1 - int(side):
                return int(v in (0, 1, 3) or full and v == 2)
            if h == 3 - int(side):
                return int(v in (1, 2, 3))
            if h == 2 + int(side):
                if v < 4:
                    return int(v in (0, 1) or full and v == 2)
                return None if full else int(v == 4)
            return 0 if v == 0 else None

        l, r = h - a, k - b
        if l == 0 or r == 0:
            return int(l >= 4 or r >= 4)
        if l < 4 and r < 4:
            return int((l, r) == (3, 2) or (not full and (l, r) == (2, 3)))
        if not full and (l < 4 or r < 4):
            inner, extra, size = (l, r, j) if l < 4 else (r, l, i)
            if extra == 4:
                return 0
            if size == 3 and inner == 1:
                return 1
        return None

    autos = [list(range(len(n)))]
    if i == j and i != 2:
        left, right = list(c[1]), list(c[2])
        for indices in left, right:
            indices[2:4] = indices[2:4][::-1]
        autos.append([1, 0, 3, 2, 4] + right + left)
    if not full:
        for q in list(autos):
            t = q.copy()
            for start in (0, a + 2, b + 2):
                t[start : start + 2] = t[start : start + 2][::-1]
            autos.append(t)
    for p in autos:
        assert all(n[g] == n[p[g]] for g in p)
        assert all(relation(v, w) == relation(p[v], p[w]) for w in p for v in p)
    z = Cover(n, c, relation, autos)
    z.build()
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, f, i, j in cases():
        print(name)
        z = system(f, i, j)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 7
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
