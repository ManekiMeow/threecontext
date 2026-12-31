"""Evaluate the seven-label Gram matrices on state-weighted H33 controls."""

from itertools import product
from math import lcm

import control
from seven_labels import add
from six_from_eleven import Cover


def check(sizes, G):
    a, b, _ = sizes
    N = len(G)
    I = [0, 1, 2, 3, 4, 5, 6 if a == 9 else 7]
    outside = range(a, N)
    M = {v: [u for u in I if G[v][u]] for v in outside}
    assert all(1 <= len(S) < 7 for S in M.values())
    parts = [I[:2], I[2:4], I[4:], sorted(set(range(a)) - set(I))]
    sides = [list(range(4))]
    bounds = {}
    for side in [range(a, a + b), range(a + b, N)]:
        group = []
        for select in [lambda m: m <= 2, lambda m: m > 2]:
            members = [v for v in side if select(len(M[v]))]
            if members:
                h = len(parts)
                group.append(h)
                parts.append(members)
                counts = {len(M[v]) for v in members}
                bounds[h] = (min(counts), max(counts))
        sides.append(group)
    context = {i: c for c, L in enumerate(sides) for i in L}
    perm = list(range(len(parts)))
    flip = [1, 0] + perm[2:]

    def adjacent(i, j):
        return 0 if context[i] == context[j] else None

    z = Cover([len(P) for P in parts], sides, adjacent, [perm, flip])
    z.build()
    start = len(z.blocks)
    add(z, [0, 1, 2], bounds)

    # Work in the nonorthogonal event basis. Each vector coefficient is
    # multiplied by L. The tensor uses 7 times the centered coordinates.
    L = lcm(*(G[i][i] for i in range(N))) * lcm(*range(1, 7))

    def dot(v, w):
        return sum(x * G[i][j] * y for i, x in v.items() for j, y in w.items())

    def vector(i, h):
        return {v: (L // G[v][v]) * sum(G[v][j] for j in parts[i]) for v in parts[h]}

    def energy(u, h):
        return sum(L**2 * G[u][v] ** 2 // G[v][v] for v in parts[h])

    def assign(key):
        name, *t = key
        if name == "p":
            return L**2 * sum(G[u][u] for u in parts[t[0]])
        if name == "u":
            return L**2 * sum(G[u][v] for u in parts[t[0]] for v in parts[t[1]])
        if name == "tr":
            i, h = t
            return len(parts[i]) * sum(energy(u, h) for u in parts[i])
        if name == "g":
            i, h, j, r = t
            return dot(vector(i, h), vector(j, r))
        if name == "label":
            _, h, i, j = t
            x, y = vector(i, h), vector(j, h)
            return sum(
                (7 - len(M[v])) * G[v][v] * x[v] * y[v] // len(M[v]) for v in parts[h]
            )
        assert name == "moment" and z.ids[key] == 0
        return L**2 * sum(G[u][u] for u in range(a))

    def label(u, r):
        return 7 * int(u == r) - 1

    def tensors():
        out = {}
        for h in bounds:
            for i in range(3):
                x = vector(i, h)
                out[h, i] = [
                    {
                        v: x[v] * sum(label(u, r) for u in M[v]) // len(M[v])
                        for v in parts[h]
                    }
                    for r in I
                ]
        root = []
        for r in I:
            v = {u: L * label(u, r) for u in I}
            for h in bounds:
                for y in parts[h]:
                    centered = (L // G[y][y]) * sum(G[y][u] * label(u, r) for u in M[y])
                    v[y] = sum(out[h, i][I.index(r)][y] for i in range(3)) - centered
            root.append(v)
        return [root] + list(out.values())

    def gram(T, x, y):
        return (
            sum(
                u * v * dot(T[i][r], T[j][r])
                for i, u in x
                for j, v in y
                for r in range(7)
            )
            // 7
        )

    vals = [0] * len(z.ids)
    sym = [[(0, 1)]]
    alt = []
    for i in range(1, 3 * len(bounds) + 1, 3):
        sym.extend([[(i, 1), (i + 1, 1)], [(i + 2, 1)]])
        alt.append([(i, 1), (i + 1, -1)])
    expected = [[[0] * len(rows) for _ in rows] for rows in [sym, alt]]
    for _ in range(2):
        for key, index in z.ids.items():
            vals[index] += assign(key)
        T = tensors()
        for block, rows in zip(expected, [sym, alt]):
            for i, j in product(range(len(rows)), repeat=2):
                block[i][j] += 6 * gram(T, rows[i], rows[j])
        parts[0], parts[1] = parts[1], parts[0]

    def value(row):
        return sum(v * vals[i] for i, v in row.items())

    assert all(value(row) == 0 for row in z.eq)
    assert all(value(row) >= 0 for row in z.pos)
    numerical = [
        [[value(entry) for entry in row] for row in block] for block in z.blocks
    ]
    assert numerical[-2:] == expected
    for block in numerical:
        control.psd_rank(block)
    print(
        sizes,
        len(numerical) - start,
        "new PSD blocks,",
        sum(len(r) ** 2 for r in expected),
        "tensor entries",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for example in control.h33, control.refined_h33, control.asymmetric_h33:
        check(*example())
