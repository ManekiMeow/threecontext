"""Direct exact assignments on H33, an asymmetric split and an all-unequal split.

Run python3 -B -S control_swapped.py with assertions enabled.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import lcm

import joint_swapped
import unequal
from control import (
    asymmetric_h33,
    assignment,
    h33,
    observe,
    psd_rank,
    refined_h33,
    second_projections,
)


def direct(data, orders):
    """Sum the integrands in physical context orders before any identifications."""
    G, E = data.G, data.E
    D = G[-1][-1]
    result = defaultdict(Q)
    for o, permutations in orders.items():
        a, b, c = o
        weight = Q(1, len(permutations))
        for order in permutations:
            A, B, C = ctx = [set(data.C[k]) for k in order]

            def degree(i):
                return tuple(len(E[i] & target) for target in ctx if i not in target)

            def endpoint_class(j):
                first, second = degree(j)
                if first < 3 or second < 3:
                    return int(first >= 3)
                return 4 if first > 3 else 3 if second > 3 else 2

            def z(i, j):
                return Q(G[i][j] ** 2, G[i][i] * G[j][j])

            for i in A:
                d = degree(i)
                t = Q(10 * G[i][i], D)
                result["joint", "half_second", (o, d)] += weight * t**2 / (2 * a)
                L, R = [defaultdict(Q), defaultdict(Q)]
                for side, sums in ((B, L), (C, R)):
                    for j in E[i] & side:
                        sums[endpoint_class(j)] += z(i, j)
                result["spectral", "root", "diag", o, d] += weight * sum(L.values()) ** 2 / a
                result["spectral", "root", "diag_mix", o, d] += (
                    weight * sum(L.values()) * sum(R.values()) / a
                )
                for x in range(5):
                    for y in range(5):
                        result["wedge_same", o, d, x, y] += weight * L[x] * L[y] / a
                        result["wedge_cross", o, d, x, y] += weight * L[x] * R[y] / a

                for j in E[i] & B:
                    for k in E[i] & C:
                        count = len(E[j] & E[k] & A)
                        ends = [
                            tuple(min(4, value) for value in degree(vertex)[::-1])
                            for vertex in (j, k)
                        ]
                        if b == c:
                            ends.sort()
                        key = (*ends, count)
                        q = Q(10 * (G[j][i] + G[k][i]), D)
                        for idx, val in enumerate((q * q, q * t, t * t)):
                            result["path_cov", o, key, idx] += weight * val / (2 * a * b * c)

                for dest, partners in enumerate((A - {i}, B)):
                    factor = weight / (a * len(partners))
                    for j in partners:
                        n = tuple(
                            (
                                len((E[i] - E[j]) & side - {j}),
                                len((E[j] - E[i]) & side - {i}),
                                len(E[i] & E[j] & side),
                            )
                            for side in ctx
                        )
                        e = degree(j)
                        if j not in E[i]:
                            result["pair_t2", dest, o, n] += factor * t**2
                        if j in E[i]:
                            key = (o, 1, True, n)
                            result["joint", "square", key] += factor * z(i, j)
                            result["joint", "half_product", key] += factor * t * Q(5 * G[j][j], D)
                            result["wedge_fourth", key] += factor * z(i, j) ** 2
                            result["wedge_second", o, d, e] += factor * t**2
                            result["path_edge", key] += factor * Q(10 * G[i][j], D) ** 2
                            continue
                        label = (
                            (0, e[1]) if dest else e,
                            tuple(cell[2] for cell in n[1 + dest :]),
                            tuple(4 if x >= 4 else 3 for x in d),
                        )
                        vals = []
                        for pos, side in enumerate(ctx[1 + dest :]):
                            common = E[i] & E[j] & side
                            vals.append(sum(G[j][r] for r in common))
                            projection = sum(Q(G[i][r] * G[r][j], G[r][r]) for r in common)
                            result["spectral", "pair", "norm", dest, o, n, pos] += (
                                factor * projection**2 / (G[i][i] * G[j][j])
                            )
                        scale = factor * 10 / (D * G[j][j])
                        result["swap", o, dest, label, "norm"] += scale * vals[0] ** 2
                        if not dest:
                            result["swap", o, dest, label, "mix"] += scale * vals[0] * vals[1]
    return result


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    bank = unequal.build(sizes, records=records, twice=True, star=True)
    matrices = second_projections(named.data, orders, bank)
    values, _ = assignment(named, orders, bank, matrices)
    row_lists = (bank.eq, bank.pos, bank.blocks)
    offset = tuple(map(len, row_lists))
    old = len(bank.ids)
    joint_swapped.apply(bank)
    tables = direct(named.data, orders)
    for key, idx in bank.ids.items():
        if idx >= old:
            assert key in tables, key
            assert abs(tables[key]) <= 10
            values[idx] = tables[key] * values[0]
    den = lcm(*(v.denominator for v in values.values()))
    exact = {}
    for idx, x in values.items():
        assert (den * x).denominator == 1
        exact[idx] = int(den * x)

    def evaluate(row):
        return sum(exact[j] * c for j, c in row.items())

    equations, positive, blocks = (rows[start:] for start, rows in zip(offset, row_lists))
    for k, row in enumerate(equations):
        assert evaluate(row) == 0, (sizes, "eq", k, evaluate(row))
    for k, row in enumerate(positive):
        assert evaluate(row) >= 0, (sizes, "pos", k, evaluate(row))
    for k, block in enumerate(blocks):
        matrix = [[evaluate(row) for row in line] for line in block]
        try:
            psd_rank(matrix)
        except AssertionError as error:
            raise AssertionError((sizes, "block", k, len(block))) from error
    print(sizes, "new eq", len(equations), "pos", len(positive), "PSD", len(blocks), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for example in (h33, asymmetric_h33, refined_h33):
        check(*example())
