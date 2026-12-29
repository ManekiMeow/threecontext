"""Recompute the signed matching Grams from physical vectors and a recurrence."""

from collections import defaultdict
from functools import cache
from itertools import permutations

import joint_harmonic
from control import asymmetric_h33, h33, refined_h33, psd_rank
from control_full import instance


@cache
def match(level, counts):
    if not level:
        return 1
    # Choose the first edge, then remove its two endpoints.
    tot = 0
    for i, j, sgn in ((0, 3, 1), (1, 2, -1)):
        if counts[i] and counts[j]:
            smaller = list(counts)
            smaller[i] -= 1
            smaller[j] -= 1
            tot += sgn * counts[i] * counts[j] * match(level - 1, tuple(smaller))
    v, r = divmod(tot, level)
    assert r == 0
    return v


def weight(j, universe, a, b):
    if not j:
        return 1
    cells = [0] * 4
    for u in universe:
        cells[int(u in a) + 2 * int(u in b)] += 1
    return match(j, tuple(cells))


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    blocks = joint_harmonic.apply(s, mode="full", levels=(1, 2, 3), mixed=((1, 1), (2, 1)))
    G, E = data.G, data.E
    D = G[-1][-1]
    direct = defaultdict(int)
    for perm in permutations(range(3)):
        o = tuple(sizes[k] for k in perm)
        if o[0] > o[2]:
            continue
        A, B, C = [set(data.C[k]) for k in perm]
        columns = {}
        for x, side in enumerate((A, C)):
            for i in side:
                other = C if x == 0 else A
                S = E[i] & B
                T = E[i] & other
                v = [
                    data.vec([data.state]),
                    data.vec([i]),
                    data.vec(S),
                    data.vec(T),
                    data.vec(B, root=i),
                ]
                columns[i] = (x, len(S), len(T)), v
        for i, (l, v) in columns.items():
            for j, (r, w) in columns.items():
                g = [[D * data.x(x, y) for y in w] for x in v]
                a, b = 10 * G[i][i], 10 * G[j][j]
                mass = [[10 * data.L**2 * x * y for y in (D, b)] for x in (D, a)]
                H = B & E[i] & E[j]
                common = [[0] * 5 for _ in range(5)]
                for z in H:

                    def prod(col):
                        return sum(f * G[z][u] for u, f in col)

                    for m, x in enumerate(v):
                        for n, y in enumerate(w):
                            common[m][n] += 10 * D * prod(x) * prod(y) // G[z][z]
                residual = [
                    [len(H) * x - y for x, y in zip(row, sub)] for row, sub in zip(g, common)
                ]
                for order, key, side in blocks:
                    if o != order or side is not None and (l[0] != side or r[0] != side):
                        continue
                    kind, level, t = key
                    if kind in ("endpoint", "residual"):
                        if not H:
                            continue
                        k = weight(level, B - {min(H)}, E[i], E[j])
                        matrix = [z[:2] for z in common[:2]] if kind == "endpoint" else residual
                    else:
                        k = weight(level, B, E[i], E[j]) * weight(t, A if side else C, E[i], E[j])
                        matrix = g if kind == "vector" else mass
                    if k:
                        for m, row in enumerate(matrix):
                            for n, x in enumerate(row):
                                direct[(o, key, side), (l, m), (r, n)] += k * x
    count = 0
    for key, (labels, block) in blocks.items():

        def val(row):
            return D * data.unit * len(s.aut) * sum(values[u] * v for u, v in row.items())

        actual = [[val(q) for q in row] for row in block]
        for i, x in enumerate(labels):
            for j, y in enumerate(labels):
                assert actual[i][j] == direct[key, x, y] * values[0], (key, x, y)
        psd_rank(actual)
        count += len(block) ** 2
    print(sizes, len(blocks), "matching matrices", count, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
