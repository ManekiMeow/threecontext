"""Entry checks for every Bessel block on H33 and its labelled splits."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import lcm

import tt_high_residual as fit
from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify


def direct(data):
    G = data.G
    D, L = G[-1][-1], data.L
    p = [Q(m, D) for m in G[-1]]
    delta = [1 - 9 * x for x in p]
    E = data.E
    values = defaultdict(Q)
    blocks = {}

    def combine(*summands):
        r = defaultdict(int)
        for coeff, vector in summands:
            for index, x in vector:
                r[index] += coeff * x
        return tuple(sorted((i, x) for i, x in r.items() if x))

    @cache
    def inner(x, y):
        return Q(sum(a * b * G[i][j] for i, a in x for j, b in y), L * L * D)

    @cache
    def bases(i, order, placed):
        # Construct all three cells first. Merge only afterwards.
        n, z = [], []
        for target in order:
            neighbors = E[i].intersection(data.C[target])
            n.append(tuple((t, L) for t in sorted(neighbors)))
            z.append(tuple((t, 3 * G[i][t] * (L // G[t][t])) for t in sorted(neighbors)))
        n.append(combine((1, ((-1, L),)), (-1, n[0]), (-1, n[1])))
        z.append(combine((-3, ((i, L),)), (1, z[0]), (1, z[1])))
        if placed:
            n = [n[1], combine((1, n[2]), (-1, n[0]))]
            z = [z[1], combine((1, z[2]), (-1, z[0]))]
        return [combine((1, a), (-1, b)) for a, b in zip(n, z)], z

    @cache
    def block(i, j, perm, dest, complement):
        R, Z = bases(i, perm[1:], dest)
        source = Z if complement else R
        coeff = 1 - delta[i] if complement else delta[i]
        other = (perm[0], perm[2]) if dest else perm[1:]
        right_r, right_z = bases(j, other, dest)
        target = right_r + right_z
        k = len(source)
        m = [[0] * (3 * k) for _ in range(3 * k)]
        for a, x in enumerate(source):
            for b, y in enumerate(source):
                if coeff:
                    m[a][b] = inner(x, y) / coeff
                else:
                    assert inner(x, y) == 0
                    m[a][b] = int(a == b) * Q(1 + int(k == 2 and a == 1), 3)
            for b, y in enumerate(target, k):
                m[a][b] = m[b][a] = 10 * inner(x, y)
        for a, x in enumerate(target, k):
            for b, y in enumerate(target, k):
                m[a][b] = 100 * coeff * inner(x, y)
        return m

    for perm in permutations(range(3)):
        A, B, _C = ctx = tuple(data.C[i] for i in perm)
        o = tuple(map(len, ctx))
        scale = sum(tuple(data.sizes[i] for i in u) == o for u in permutations(range(3)))
        for i in A:
            for dest, partners in enumerate((A, B)):
                for j in partners:
                    if i == j:
                        continue
                    cells = []
                    for group in ctx:
                        x = E[i].intersection(group) - {j}
                        y = E[j].intersection(group) - {i}
                        cells.append((len(x - y), len(y - x), len(x & y)))
                    unit = Q(1, scale * len(A) * (len(partners) - int(not dest)))
                    profile = o, dest, j in E[i], tuple(cells)
                    for side in range(1 + dest, 3):
                        group = ctx[side]
                        key = ("tt_rescale", *profile, side)
                        m = E[i].intersection(group)
                        n = E[j].intersection(group)
                        R = sum((G[t][t] - 3 * G[i][t]) ** 2 * Q(1, D * G[t][t]) for t in m)
                        if not delta[i]:
                            assert R == 0
                        values[(*key, "source_r")] += unit * (R / delta[i] if delta[i] else Q(1, 3))
                        values[(*key, "source_z")] += unit * sum(
                            Q(G[i][t] ** 2, G[t][t] * G[i][i]) for t in m
                        )
                        values[(*key, "target_n")] += unit * delta[i] * sum(p[t] for t in n)
                        values[(*key, "target_z")] += (
                            unit * delta[i] * 9 * sum(Q(G[j][t] ** 2, G[t][t] * D) for t in n)
                        )
                    for k in (0, 1):
                        actual = block(i, j, perm, dest, k)
                        if (profile, k) not in blocks:
                            blocks[profile, k] = [[0] * len(actual) for _ in actual]
                        y = blocks[profile, k]
                        for index, row in enumerate(actual):
                            for j0, v in enumerate(row):
                                if v:
                                    y[index][j0] += unit * v
    return values, blocks


def expected(bank, blocks, mode):
    for o, p in fit.profiles(bank):
        profile = o, p.colours[1], bool(p.edges), p.counts
        for k in (0, 1):
            mat = blocks[profile, k]
            if mode == "rescaled":
                yield mat
                continue
            n = len(mat) // 3
            signs = [(*sign, 1) for sign in product((-1, 1), repeat=n - 1)]
            for a, b in product(signs, repeat=2):
                out = [[0] * 3 for _ in range(3)]
                for i, u in enumerate((a, b, b)):
                    for j, v in enumerate((a, b, b)):
                        out[i][j] = sum(
                            x * y * mat[n * i + h][n * j + l]
                            for h, x in enumerate(u)
                            for l, y in enumerate(v)
                        )
                yield out


def check(sizes, gram):
    data, s, old = instance(sizes, gram)
    direct_values, blocks = direct(data)
    for mode in ("arrows", "rescaled"):
        s.eq, s.pos, s.blocks = [], [], []
        fit.apply(s, mode=mode, complement=True)
        v = old.copy()
        for key, i in s.ids.items():
            if i not in v:
                assert key[0] == "tt_rescale"
                v[i] = direct_values[key] * old[0]
                assert 0 <= v[i] <= old[0]
        den = lcm(*(x.denominator for x in v.values()))
        vals = {i: int(x * den) for i, x in v.items()}
        for G, H in zip(s.blocks, expected(s, blocks, mode), strict=True):
            for row, reference in zip(G, H, strict=True):
                for f, truth in zip(row, reference, strict=True):
                    assert sum(vals[i] * x for i, x in f.items()) == truth * vals[0]
        verify(s, vals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
