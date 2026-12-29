"""In the balanced 47-edge case the degree-four events have 1..6 mutual contacts."""

import gzip
import json
import sys
from pathlib import Path
from dense_compact import problem
from tt_30 import check, certificate

FILE = Path(__file__).with_suffix(".json.gz")


def model(empty):
    P = {4: 3, 5: 7}
    s = problem([P, P], split=True)
    eq, pos = s.eq, s.pos
    for side in range(2):
        rev = 1 - side
        for d, m in P.items():
            eq["supply", side, d][0] = -m
            for h in range(4):
                t = s.var()
                eq["supply", side, d][t] = 1
                if empty:
                    eq["fix", side, d][0] = 0 if d == 4 else -12
                    eq["fix", side, d][t] = h
                elif d == 4:
                    pos["large", side][0] = -7
                    pos["large", side][t] = h
                a, b = (1, 1) if d == 4 else (20, 21)
                row = pos["single", side, d, h]
                n = next(j for j, v in row.items() if v == 1)
                pos["cap0", t].update({t: a, n: -b})
                for z in range(2 * d - 2, 2 * d + 1):
                    pos["sect", t, z].update({t: 12 * z * z, n: -3 * (6 + z) ** 2})
                for f, mul in [(4, h), (5, d - h)]:
                    pos["max", t, f][t] = mul
                eq["global", t][t] = -9
                # The column triple in the opposite orientation is allocated as u,z,b.
                for j, v in row.items():
                    if v != -1:
                        continue
                    u = j - 2
                    eq["global", t][u] = 1
                    if not pos["neigh", rev, d].get(u):
                        continue
                    f = next(
                        dd
                        for dd in P
                        if any(u in eq["cc", nn, d] for nn in pos["cap", rev, dd] if nn)
                    )
                    pos["max", t, f][u] = -1
                    for z in range(2 * d - 2, 2 * d + 1):
                        pos["sect", t, z][u] = 108 - 12 * z - z * z
    return s


def run(create=False):
    data = [] if create else json.loads(gzip.decompress(FILE.read_bytes()))
    for i in range(2):
        s = model(i == 0)
        if create:
            data.append(certificate(s))
        print(i, s.size, check(s, data[i]))
    if len(data) != 2:
        raise ValueError("coverage")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
