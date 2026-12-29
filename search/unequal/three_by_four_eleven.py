"""Last third-context projected cells in sizes 10,10,11."""

from three_by_four import ALLOWED, system, check, propose
from itertools import permutations, combinations
import gzip
from pathlib import Path
import json


def cases(ds):
    masks = set()
    for pair in combinations([3, 5, 6], 2):
        for last in range(8):
            occ = (1, 2, 4) + pair + ((last,) if last else ())

            def relabel(p):
                return tuple(
                    sorted(sum(1 << j for i, j in enumerate(p) if h >> i & 1) for h in occ)
                )

            masks.add(min(relabel(p) for p in permutations(range(3)) if not ds[0] or p[2] == 2))
    yield from sorted(masks)


def extend(ds, occ):
    base, eq, pos = system(ds)
    size = base + 3 * len(set(occ))

    def lift(row):
        return [
            row[i * base + j] if max(i, j) < base else 0 for i in range(size) for j in range(size)
        ]

    eq, pos = list(map(lift, eq)), list(map(lift, pos))

    def vec(i):
        return [int(j == i) for j in range(size)]

    def g(x, y):
        return [a * d + b * c for a, b in zip(x, y) for c, d in zip(x, y)]

    def sub(v, w, a=1, b=1):
        return [a * x - b * y for x, y in zip(v, w)]

    def triple(i):
        return tuple(vec(i + j) for j in range(3))

    P = vec(0)
    X = [triple(1 + 3 * i) for i in range(3)]
    Y = [(h, triple(10 + 3 * j)) for j, h in enumerate(i for i, d in enumerate(ds) if d)]
    C = {h: triple(base + 3 * j) for j, h in enumerate(sorted(set(occ)))}
    C[0] = tuple([p - sum(x[j][i] for x in C.values()) for i, p in enumerate(P)] for j in range(3))
    seen = []
    for h, (z, a, b) in C.items():
        m = occ.count(h) if h else 11 - len(occ)
        for t in (a, b):
            eq.append(sub(g(t, P), g(z, P)))
        eq.append(sub(g(z, P), g(z, z)))
        pos.append(sub(g(P, P), g(z, P), m, 9))
        if m == 1:
            eq.append(g(a, b))
        else:
            pos.append(sub(g(z, P), g(a, b), m - 1, 8))
        for w in seen:
            eq.append(g(z, w))
        seen.append(z)
        for w, d, e in C.values():
            eq.append(sub(g(a, d), g(a, w)))
            eq.append(sub(g(b, e), g(b, w)))
        for j, (y, d, e) in Y:
            eq.append(sub(g(z, y), g(z, e)))
            eq.append(sub(g(z, y), g(b, y)))
            eq.append(sub(g(z, d), g(a, d)))
            eq.append(sub(g(a, y), g(a, d)))
            if h & j:
                eq.append(g(z, y))
        for i, (x, d, e) in enumerate(X):
            eq.append(sub(g(x, z), g(x, a)))
            eq.append(sub(g(x, z), g(z, e)))
            eq.append(sub(g(x, b), g(d, b)))
            eq.append(sub(g(z, d), g(d, b)))
            eq.append(g(x, b) if h >> i & 1 else g(x, z))
    return size, eq, pos


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    data = {} if generate else json.loads(gzip.decompress(path.read_bytes()))
    tested = 0
    for ds in sorted(ALLOWED):
        for occ in cases(ds):
            key = str(ds[0]) + "-" + "".join(map(str, occ))
            args = extend(ds, occ)
            if generate:
                data[key] = propose(*args)
            check(*args, data[key])
            tested += 1
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    print(tested, "excluded eleven profiles")


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
