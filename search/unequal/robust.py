"""Reprove the 31-event degree obstruction for relative errors up to 1/2000."""

import gzip
import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import fans
import local
from profiles import diagrams, uniform_type, orders
from unequal import Bank, View

D = 2000
FILE = Path(__file__).with_name("robust.json.gz")


def inputs():
    eps = Q(1, D)
    for o in orders(local.SHAPE):
        a, b, c = o
        for i, j in product(range(1, b), range(1, c)):
            x, y = Q(i, b), Q(j, c)
            z = 1 - (x + y) * (1 - eps)
            if z <= 0:
                continue
            if (1 - eps) * (1 / (x * (1 + eps)) + 1 / (y * (1 + eps)) + 1 / z) <= a:
                if not uniform_type(o, (i, j)):
                    raise ValueError(o, i, j)
    if 2 * (1 - eps) / 10 <= Q(8, 45):
        raise ValueError("private cells")
    if (1 + 3 * eps) ** 2 < (1 + eps) / (1 - eps) or (1 - 3 * eps) ** 2 > (1 - eps) / (1 + eps):
        raise ValueError("ratio")
    lower = Q(1, 11) - Q(10, 3) * eps - eps
    if lower <= 0 or lower**2 <= 100 * eps / (9 * (1 - eps)):
        raise ValueError("distant pair")


def mass(s, w, n, k, denom=D):
    # w = ten times the mass of k events in a size n context
    value = denom * (n * w - 10 * k * s.one)
    s.pos.extend([10 * k * s.one - value, 10 * k * s.one + value])


def pair(entry, denom=D, *, complement=False, two=False):
    o, dest, edge, n = entry
    s = Bank(o)
    v = View(s, o)
    p = v.pair_block((0, 0), (), n)
    v.limit(p, False)
    s.eq.append(p.r - s.one)
    for i in (1, 2):
        mass(s, p.g[i][i], 10, 1, denom)
    for i, (side, mask) in enumerate(p.cells, 3):
        mass(s, p.g[i][i], o[side], n[side][mask - 1], denom)
    if complement:
        for side in (1, 2):
            rows = [j for j, (a, _) in enumerate(p.cells, 3) if a == side]
            w = 10 * s.one - fans.total(p.g[j][j] for j in rows)
            mass(s, w, o[side], o[side] - sum(n[side]), denom)
    if two:
        if n[2][2] != 1:
            raise ValueError("the common cell must be a singleton")
        j = p.cell(2, 3)
        s.eq.append(p.g[1][j] + p.g[2][j] - p.g[j][j])
    return s


def fan(k, b, c, denom=D):
    s = fans.gram(k, b, c)
    g = s.blocks[0]
    for i in range(1, k + 1):
        p = s.var("prob", i)
        g[0][i] = g[i][0] = g[i][i] = p
        mass(s, p, 10, 1, denom)
    # Rebuild cell masses and state equations with the perturbed diagonals.
    s.eq = []
    start = k + 1
    for side, counts in ((10, b), (11, c)):
        j = start
        for w in counts:
            if w:
                mass(s, g[j][j], side, w, denom)
                j += 1
        for i in range(1, k + 1):
            s.eq.append(g[i][i] - fans.total(g[i][h] for h in range(start, j)))
        start = j
    if start != len(g):
        raise ValueError("cell count")
    return s


def models():
    inputs()
    records = {(local.SHAPE, *x) for x in diagrams(local.SHAPE, 1, 12, False, True) if x[0] == 0}
    survivors = local.check()
    # Read the former eliminations as a list of proposals. For each one
    # actually used below we require a new dual with relaxed mass bounds.
    skip = ((0, 0, 0), (3, 3, 0), (3, 3, 2))
    used = sorted({local.orbit(t) for t in records - survivors if t[3] != skip})
    if len(used) != 87:
        raise ValueError("pair list changed")
    for entry in used:
        yield pair(entry)
    remaining = {t for t in records if local.orbit(t) not in used}
    for _, _, _, (_, y, z) in remaining:
        types = sorted((y[i] + y[2], z[i] + z[2]) for i in range(2))
        if min(y[2], z[2]) >= 2:
            if (y[2], z[2]) != (2, 2) or tuple(types) not in (
                ((3, 4), (4, 3)),
                ((3, 4), (4, 4)),
                ((4, 4), (4, 4)),
            ):
                raise ValueError("double pair")
    if set(fans.triples(remaining)) != set(fans.triples(survivors)):
        raise ValueError("triple list changed")
    for k, b, c in fans.problems(remaining):
        yield fan(k, b, c)


def generate():
    from generate import solve, round_dual

    for s in models():
        cert = round_dual(s, solve(s))
        if not local.verdict(s, cert):
            raise ValueError("no strict separation")
        yield cert


if __name__ == "__main__":
    count = 0
    with gzip.open(FILE) as f:
        for i, (s, cert) in enumerate(zip(models(), json.load(f), strict=True)):
            if not local.verdict(s, cert):
                raise ValueError("failed", i)
            count += 1
    print(count, f"verified certificates with relative radius 1/{D}")
