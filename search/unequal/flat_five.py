"""Small Gram checks excluding degree five between two flat tens."""

import gzip
import json
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

from fans import gram
from local import verdict
from unequal import Bank, Form, total

FILE = Path(__file__).with_suffix(".json.gz")


def same(e, m, test, d=5):
    # Scaled by ten. Two A marks x,z with B degrees d and e,
    # sharing m B neighbors. The three C cells can have arbitrary mass.
    B = (d - m, e - m, m)
    s = gram(2, B, (1, 1, 1))
    g = s.blocks[0]
    b = {mask: j + 3 for j, mask in enumerate(i for i, t in enumerate(B, 1) if t)}
    start = 3 + len(b)
    v = [start, start + 2]
    u = [j for i, j in b.items() if i & 1]
    # Replace all size-dependent equations. B is flat, C unrestricted.
    s.eq = [g[j][j] - B[i - 1] * s.one for i, j in b.items()]
    for row in g[1:3]:
        s.eq.append(total(row[j] for j in b.values()) - s.one)
        s.eq.append(total(row[start:]) - s.one)
    if d == 4:
        return s
    for row in g:
        s.eq.append(
            5 * row[1] + 2 * row[0] - 3 * total(row[j] for j in u) - 4 * total(row[j] for j in v)
        )
    val = g[2][start + 2]
    if test == "low":
        s.pos.append(-1 * val)
    elif test == "high":
        s.pos.append(5 * val - 2 * s.one)
    return s


def opposite():
    # Two marks y,z from W have disjoint four-event A lists G,H.
    # C cells split by membership in V and by their mask toward y,z.
    s = Bank((10, 10, 11))
    psi, x, y, z, U, G, H = range(7)
    C = range(7, 15)
    V = range(11, 15)
    marks = {y: 1, z: 2}

    def mask(i):
        return i - G + 1 if i in (G, H) else (i - 7) % 4

    def norm(i):
        return [10, 1, 1, 1, 5, 4, 4][i] * s.one if i < 7 else s.var("cell", i)

    def dot(i, j):
        if i > j:
            return dot(j, i)
        if i == psi or i == j:
            return norm(j)
        if i == x:
            if j != U and j not in V:
                return Form()
        elif i in marks:
            if j <= U or not mask(j) & marks[i]:
                return Form()
        elif i == U:
            if j in V:
                return Form()
        elif i in (G, H):
            if j < 7 or mask(i) & mask(j):
                return Form()
        else:
            return Form()
        return s.var("dot", i, j)

    g = [[dot(i, j) for j in range(15)] for i in range(15)]
    s.blocks.append(g)
    for row in g:
        s.eq.append(5 * row[x] + 2 * row[psi] - 3 * row[U] - 4 * total(row[i] for i in V))
        s.eq.append(row[psi] - total(row[i] for i in C))
    for i, j in ((y, G), (z, H)):
        s.eq.append(g[i][j] - s.one)
    return s


def arithmetic():
    # Only for |V|=4. Bound a C probability outside V.
    Q = Fraction
    for a, u, v in product(range(1, 8), repeat=3):
        h = 10 - a - u - v
        if h <= 0:
            continue
        r = Q(10, a) + Q(40, 9 * u) + Q(10, 9 * v) + Q(10, h)
        if r < Q(55, 6) or (v >= 3 and r <= Q(220, 21)):
            raise ValueError("sector", a, u, v)
        if v == 2:
            if r < Q(85, 9):
                raise ValueError("split sector", a, u, v)
            if r < Q(19, 2) and (a, u) != (3, 2):
                raise ValueError("exception", a, u, v)
    if 4 * Q(2, 19) + 3 * Q(6, 55) >= Q(3, 4):
        raise ValueError("four")
    if 2 * Q(2, 19) + 2 * Q(6, 55) + Q(3, 10) >= Q(3, 4):
        raise ValueError("last row")


def models():
    arithmetic()
    for e in (3, 4, 5):
        for m in range(e):
            tests = ("low", "high") if (e, m) in ((3, 1), (4, 2)) else ("degree",)
            for test in tests:
                yield (e, m, test), same(e, m, test)
    yield "opposite", opposite()
    yield "three common", same(4, 3, "common", d=4)


def run(create=False):
    if create:
        from generate import round_dual, solve

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    for i, (name, s) in enumerate(models()):
        if create:
            ans = solve(s, options={"static_regularization_constant": 1e-6})
            if ans.z[0] >= 0:
                raise ValueError("no contradiction", name, ans.status)
            data.append(round_dual(s, ans))
        if not verdict(s, data[i]):
            raise ValueError("bad certificate", name)
    if i + 1 != len(data):
        raise ValueError("unused data")
    print("verified", i + 1, "flat-ten certificates")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
