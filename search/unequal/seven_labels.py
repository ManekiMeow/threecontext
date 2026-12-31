"""Bound the T-degree of b_* using labels on seven events. See SEVEN_LABELS.md."""

import argparse
import gzip
import json
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path

from six_companion_star import system as star
from six_from_eleven import verify
from unequal import Form, total

FILE = Path(__file__).with_suffix(".json.gz")
CASES = ((2, 3), (1, 3), (1, 2))


def add(z, roots, bounds):
    """Use only the columns projecting the indicated root groups."""
    roots = tuple(sorted(roots))
    n = sum(z.n[i] for i in roots)
    q = lcm(*(z.n[i] for i in roots))
    targets = {h: [i for i in roots if z.adj(h, i) != 0] for h in bounds}
    assert set(targets) == {h for i in roots for h in z.N[i]}
    assert all(1 <= lo <= hi < n for lo, hi in bounds.values())

    def D(h, i, j):
        key = min((g[h], *sorted((g[i], g[j]))) for g in z.autos)
        return z.var("label", roots, *key)

    def G(h, i, j):
        return z.gram((i, h), (j, h))

    def scaled_energy(i, h):
        if z.n[i] == 1:
            return q * G(h, i, i)
        # tr = n_i times the sum of individual weighted energies.
        return (q // z.n[i]) * z.var("tr", *z.red(i, h))

    for h, cols in targets.items():
        if z.red(h) != (h,):
            continue
        lo, hi = bounds[h]
        if lo == hi:
            for i, j in combinations_with_replacement(cols, 2):
                z.eq.append(hi * D(h, i, j) - (n - hi) * G(h, i, j))
        else:
            z.blocks.append(
                [[hi * D(h, i, j) - (n - hi) * G(h, i, j) for i in cols] for j in cols]
            )
            z.blocks.append(
                [[(n - lo) * G(h, i, j) - lo * D(h, i, j) for i in cols] for j in cols]
            )

    def residual(h, i, j):
        value = n * scaled_energy(i, h) if i == j else Form()
        return value - q * (G(h, i, j) + D(h, i, j))

    norm = (q * (n - 1)) * total(z.p(i) for i in roots)
    for h in sorted(targets):
        cols = targets[h]
        block = [[residual(h, i, j) for i in cols] for j in cols]
        norm = norm - total(total(row) for row in block)
        if z.red(h) == (h,):
            z.blocks.append(block)

    def entry(a, b):
        if not a and not b:
            return norm
        if not b:
            return entry(b, a)
        if not a:
            h, j = b
            return q * total(D(h, i, j) for i in targets[h])
        h, i = a
        t, j = b
        if t == h:
            return q * D(h, i, j)
        return (-q) * z.gram((i, h), (j, t))

    columns = [()] + [(h, i) for h, cols in targets.items() for i in cols]
    for g in z.autos:
        assert {g[i] for i in roots} == set(roots)
        assert all(bounds[g[h]] == bounds[h] for h in targets)
        assert {tuple(g[i] for i in c) for c in columns} == set(columns)
    flip = next(
        g
        for g in z.autos
        if any(g[i] != i for i in z.V) and all(g[g[i]] == i for i in z.V)
    )
    sums, differences = [], []
    for c in columns:
        orbit = {tuple(g[i] for i in c) for g in z.autos}
        if c == min(orbit):
            sums.append([(i, 1) for i in sorted(orbit)])
        r = tuple(flip[i] for i in c)
        if c < r:
            differences.append([(c, 1), (r, -1)])
    for group in (sums, differences):
        z.blocks.append(
            [
                [total(x * y * entry(a, b) for a, x in u for b, y in v) for u in group]
                for v in group
            ]
        )
    z.dedup()


def system(k, h):
    z = star(k, h, 2, 0)
    T, A, B = z.C
    _, companion, *pairs, last = A
    bounds = {companion: (k, k), last: (3, 4), B[3]: (2, 2)}
    bounds.update({d: (2, 3) for d in pairs})
    bounds.update({d: (1, 3) for d in B[:3]})
    bounds.update({d: (3, 5) for d in B[4:]})
    add(z, T[3:], bounds)
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for k, h in CASES:
        key = f"{k}-{h}"
        print(key)
        z = system(k, h)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            data[key] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, data[key])
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
