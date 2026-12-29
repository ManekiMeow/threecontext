"""Incidences of degree-two events in the eleven at three relative radii."""

import gzip
import json
import sys
from collections import Counter
from itertools import product
from pathlib import Path

from fans import total
from local import verdict
from robust import fan, mass, pair
from wider import TYPES, entries

D = 50
FILE = Path(__file__).with_suffix(".json.gz")


def signatures(h, k):
    """Order the roots x,y,z. The sole common C neighbor of x,y sees no z."""
    for d, e in TYPES:
        for a, j in [(2, 2), (2, 3), (0, 1), (0, 0)]:
            # a,j are the common B,C counts of x,z. The third choice
            # tests a second degree-two event with endpoints x,z.
            if j >= min(h, e) or (a == 0 and j == 1 and (d, e) not in [(3, 3), (3, 4)]):
                continue
            for b, l in product(range(3), range(min(k, e))):
                u = (3 - a, 3 - b, 0, d - a - b, a, b, 0)
                v = (h - 1 - j, k - 1 - l, 1, e - j - l, j, l, 0)
                if min(u) >= 0 and min(v) >= 0 and sum(u) <= 10 and sum(v) <= 11:
                    yield u, v


def charged(u, v):
    s = fan(3, u, v, D)
    g = s.blocks[0]
    start = 4
    for n, counts in ((10, u), (11, v)):
        end = start + sum(int(t > 0) for t in counts)
        m = 10 * s.one - total(g[r][r] for r in range(start, end))
        mass(s, m, n, n - sum(counts), D)
        if n == 11:
            # C mask 3 consists only of c, with endpoints x,y.
            c = start + sum(int(t > 0) for t in v[:2])
            s.eq.append(g[1][c] + g[2][c] - g[c][c])
            if u[4] == 0 and v[4] == 1:
                # The second degree-two event is C mask 5.
                j = start + sum(int(t > 0) for t in v[:4])
                s.eq.append(g[1][j] + g[3][j] - g[j][j])
        start = end
    return s


def systems():
    for (d, e, m, n), q in entries():
        if n != 1 or (d, e, m) == ((3, 4), (3, 4), 0):
            continue
        if (d, e, m) == ((3, 3), (3, 3), 0):
            radius = 61
        elif (d, e, m) == ((3, 3), (3, 4), 0):
            radius = 75
        else:
            radius = D
        yield f"pair 1/{radius}", pair(q, radius, complement=True, two=True)
    for h, k in product((3, 4), repeat=2):
        for u, v in signatures(h, k):
            kind = "double pair" if u[4] else "shared endpoint" if v[4] else "far pair"
            yield kind, charged(u, v)


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    for i, (kind, s) in enumerate(systems()):
        if create:
            data.append(round_dual(s, solve(s)))
        if not verdict(s, data[i]):
            raise ValueError("invalid certificate", i, kind)
        counts[kind] += 1
    if sum(counts.values()) != len(data):
        raise ValueError("unused data")
    print(dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
