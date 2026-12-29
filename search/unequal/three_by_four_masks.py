"""Test third-context mask coverage for each surviving K3,4 profile."""

import gzip
from itertools import combinations
import json
from pathlib import Path

from three_by_four import ALLOWED, check, propose, system


def masks():
    for absent in ([1], [4], [3, 5], [5, 6]):
        yield tuple(x for x in range(1, 8) if x not in absent)


def extra(ds, masks):
    size, eq, pos = system(ds)
    base = size
    size += sum(1 + h.bit_count() for h in masks)

    def lift(row):
        return [
            row[i * base + j] if max(i, j) < base else 0 for i in range(size) for j in range(size)
        ]

    eq, pos = list(map(lift, eq)), list(map(lift, pos))

    def vec(i):
        return [int(j == i) for j in range(size)]

    def g(x, y):
        return [a * d + b * c for a, b in zip(x, y) for c, d in zip(x, y)]

    def rest(x, ys):
        return [a - sum(b) for a, b in zip(x, zip(*ys))]

    psi = vec(0)
    X = [vec(1 + 3 * i) for i in range(3)]
    CX = [vec(3 + 3 * i) for i in range(3)]
    Y = [
        (h, vec(10 + 3 * j), vec(12 + 3 * j))
        for j, h in enumerate(i for i, d in enumerate(ds) if d)
    ]
    it = iter(vec(i) for i in range(base, size))
    cells = {h: {i: next(it) for i in range(-1, 3) if i < 0 or h >> i & 1} for h in masks}
    for i in range(3):
        diff = rest(CX[i], [u[i] for u in cells.values() if i in u])
        eq.append(g(diff, diff))
    for a, b in combinations(cells.values(), 2):
        for v in a.values():
            for w in b.values():
                eq.append(g(v, w))
    for h, cell in cells.items():
        for z in cell.values():
            for i, f in enumerate([psi] + X, -1):
                eq.append(g(z, rest(f, [cell[i]])) if i in cell else g(z, f))
            for j, f, c in Y:
                eq.append(g(z, rest(f, [c])))
                if h & j:
                    eq.append(g(z, f))
    return size, eq, pos


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    data = {} if generate else json.loads(gzip.decompress(path.read_bytes()))
    tested = 0
    for ds in sorted(ALLOWED):
        for m in masks():
            key = "".join(map(str, ds)) + "-" + "".join(map(str, m))
            args = extra(ds, m)
            if generate:
                data[key] = propose(*args)
            check(*args, data[key])
            tested += 1
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    print(tested, "excluded mask omissions")


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
