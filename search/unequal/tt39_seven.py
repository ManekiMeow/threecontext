"""Thirty-nine edges and nineteen squares force adjacency of the two degree threes."""

import gzip
import json
import sys
from pathlib import Path

from tt39_bound import profiles, residual, system, total


def centered(D, t, R):
    s = system(D, t, R)
    O = s.one
    r, p, n = R
    o = int(r is not None)
    g = range(o + 1 + sum(v > 0 for v in n))
    sets = [g, [0]]

    def y(l, i, j):
        return s.var("y", l, min(i, j), max(i, j))

    def m(l, i, j):
        return total(y(l, a, b) for a in sets[i] for b in sets[j])

    z = [
        8 * total(y(1, i, m) for i in g if i != o for m in sets[k]) - u * O
        for k, u in enumerate([18 + 2 * o, 3 + 2 * p])
    ]
    sizes = [1] * (o + 1) + [v for v in n if v]

    def diag(i):
        return y(1, i, i) if sizes[i] == 1 else s.var("tr", 1, i)

    raw = 8 * total(diag(i) for i in g if i != o) - 27 * O
    k = s.pos.index(raw)
    A = 8 * m(1, 0, 0) - 22 * O
    B = 8 * m(1, 0, 1) - 4 * O
    C = 8 * m(1, 1, 1) - (1 - 2 * t) * O
    e = 16 * m(3, 0, 0) - m(1, 0, 0) - 2 * m(1, 0, 1) - m(1, 1, 1)
    v = 9 * 333**2 * s.pos[k] + 253000 * e - 666 * (296 * z[0] + 52 * z[1])
    for a, b in [(296, 52), (244, 100)]:
        v.add(A, a * a).add(B, 2 * a * b).add(C, b * b)
    s.pos[k] = v
    return s


def run(create=False):
    f = Path(__file__).with_suffix(".json.gz")
    if create:
        from generate import round_dual, solve

        certs = []
    else:
        certs = json.loads(gzip.decompress(f.read_bytes()))
    it = iter(certs)
    count = 0
    for R in profiles(7, 0):
        count += 1
        s = centered(7, 0, R)
        if create:
            cert = round_dual(s, solve(s), 10**11)
            certs.append(cert)
        else:
            cert = next(it)
        k, r = residual(s, cert)
        if k + 100 * sum(map(abs, r.values())) >= 0:
            raise ValueError(R)
    if len(certs) != count or count != 69:
        raise ValueError("coverage")
    if create:
        f.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )
    print(count, "verified profiles")


if __name__ == "__main__":
    run("--generate" in sys.argv)
