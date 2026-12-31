"""Each of the three remaining events meets a noncentral position. See SIX_EMPTY.md."""

import argparse
import gzip
import json
from itertools import permutations
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    # m=3 both see three, 4 sees other all four. first misses 0, second misses 1 if m==3.
    for m in (3, 4):
        for j in (None, 0, 1, 2):
            if (m, j) in [(3, 1), (4, 2)]:
                continue
            yield m, j


def key(m, j):
    return f"ye{m}{j if j is not None else 'n'}"


def build(m, j):
    R = range(4)
    V = [{1, 2, 3}, set(R) - ({1} if m == 3 else set())]
    cells = {}
    for i in R:
        k = (i == j, tuple(t for t, L in enumerate(V) if i in L))
        cells[k] = cells.get(k, 0) + 1
    x = 4 + len(cells)
    f = x + 5
    b = f + 2
    n = (
        [1, 1, 1, 3]
        + list(cells.values())
        + [1, 1, 2, 2, 2, 1, 2]
        + [1, 1, 1, 1, 1, 1, 4]
    )
    c = [range(x), range(x, b), range(b, b + 7)]
    ctx = {i: h for h, g in enumerate(c) for i in g}
    assert [sum(n[i] for i in g) for g in c] == [10, 11, 10]

    def rel(i, t):
        i, t = sorted((i, t))
        if ctx[i] == ctx[t]:
            return 0
        if i < 3:
            return int(t in (x, x + 1, x + 2 + i) or b <= t < b + 4 and t != b + i)
        if i < x:
            star, hit = (False, ()) if i == 3 else list(cells)[i - 4]
            if t == x:
                return 0
            if t == f:
                return int(i == 3)
            if t == b + 3:
                return int(star)
            if t in (b + 4, b + 5):
                return int(t - b - 4 in hit)
            if star and t in (x + 1, f + 1):
                return 0
            return None
        if i in (x, x + 1):
            if t < b + 4:
                return 0
            return 1 if i == x else None
        if i < f:
            if t < b + 4:
                return int(t == b + i - x - 2)
            return None
        if i == f:
            return int(b + 3 <= t <= b + 5)
        if t == b + 3:
            return 1
        return None

    autos = []
    for p in permutations(range(3)):
        for q in range(2 if m == 3 and j != 0 else 1):
            g = list(range(len(n)))
            for t in (0, x + 2, b):
                g[t : t + 3] = [t + i for i in p]
            if q:
                for t, (r, L) in enumerate(cells, 4):
                    g[t] = 4 + list(cells).index((r, tuple(sorted(1 - i for i in L))))
                g[b + 4], g[b + 5] = b + 5, b + 4
            assert all(rel(i, t) == rel(g[i], g[t]) for i in g for t in g)
            autos.append(g)
    z = Cover(n, c, rel, autos)
    z.build()
    return z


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
    assert len(certs) == 6 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
