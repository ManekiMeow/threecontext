"""Reflected-flow exclusion of 28 edges between two positive tens."""

import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path

from edge_28 import System, columns

FILE = Path(__file__).with_suffix(".json.gz")


def problem(order):
    """Average by the degree multiset of the root’s neighbors."""
    system = System()
    eq, pos = system.eq, system.pos
    for side in range(2):
        rev = 1 - side
        p, q = order[side], order[rev]
        eq["total", side][0] = -9
        for d in p:
            for t0 in combinations_with_replacement(sorted(q), d):
                if any(t0.count(e) > q[e] for e in q):
                    continue
                h = sum(3 - e for e in t0)
                a = side, (d, t0)
                n = system.var()
                eq["total", side][n] = 1
                pos["cap", side, d][n] = -23425
                pos["cap", side, d][0] = {1: 8433, 2: 19881}.get(d, 23425) * p[d]
                pos["single", a][n] = 1
                eq["unit", n][n] = -1
                eq["inc", n][n] = 1
                for e in q:
                    eq["small", n, e][n] = -t0.count(e)
                eq["paths", n][n] = h - 2 * d
                for e, m in q.items():
                    eq["colcount", n, e][n] = -m
                    pos["neigh", side, e][0] = e * m
                # Group zero is the root. Other groups have key (intersection, degree).
                g = {(-1, d): 1}
                for f, m in p.items():
                    if m == (f == d):
                        continue
                    eq["count", n, f][n] = -m + int(f == d)
                    for s in range(min(2 * d - h, min(f, d) - int(d == f)) + 1):
                        g[(s, f)] = m - int(d == f)
                flux = [{} for _ in g]
                group_mass = []
                for i, ((s, f), m) in enumerate(g.items()):
                    y = n if i == 0 else system.var()
                    group_mass.append(y)
                    if i:
                        eq["count", n, f][y] = 1
                        eq["paths", n][y] = s
                    eq["degree", n, i][y] = -f
                    if s > 0:
                        eq["share", n, i][y] = -s
                for other, c, paths in columns(g, q):
                    e, _ = other
                    if t0.count(e) < c[0] or q[e] - t0.count(e) < 1 - c[0]:
                        continue
                    if any(sum(j for j, (_, d0) in zip(c, g) if d0 == f) > m for f, m in p.items()):
                        continue
                    if sum(max(0, s) * j for (s, _), j in zip(g, c)) > 2 * d - h:
                        continue
                    t = tuple(sorted(f for j, (_, f) in zip(c, g) for _ in range(j)))
                    b = rev, (e, t)
                    u, z, energy = system.var(), system.var(), system.var()
                    eq["colcount", n, e][u] = 1
                    eq["small", n, e][u] = c[0]
                    eq["unit", n][z] = 1
                    eq["inc", n][z] = c[0]
                    key = "cross", min(a, b), max(a, b), c[0], paths
                    eq[key][z] = 1 if a < b else -1
                    pos["neigh", side, e][u] = -c[0]
                    pos["sum", rev, e][u] = c[0]
                    pos["single", b][energy] = -1
                    system.energy(u, 1, {z: 1}, energy)
                    for i, (s, _) in enumerate(g):
                        if c[i]:
                            flux[i][z] = c[i]
                            eq["degree", n, i][u] = c[i]
                            if s > 0:
                                eq["share", n, i][u] = c[i] * c[0]
                for i, (_, f) in enumerate(g):
                    energy = system.var()
                    pos["sum", side, f][energy] = -1
                    system.energy(group_mass[i], 1, flux[i], energy)
    return system


def run(create=False):
    p = {2: 3, 3: 6, 4: 1}
    qs = [{1: 1, 3: 9}, {2: 2, 3: 8}, p]
    data = [] if create else json.loads(gzip.decompress(FILE.read_bytes()))
    for j, q in enumerate(qs):
        s = problem([p, q])
        if create:
            data.append(s.certify())
        print(p, q, s.size, s.certify(data[j]), flush=True)
    if len(data) != 3:
        raise ValueError("coverage")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
