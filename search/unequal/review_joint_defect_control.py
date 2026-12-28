"""Direct checks of the optional defect difference Grams, over both fields."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations

import control
import control_full
import joint_covariance
import review_joint as v
import review_joint_defect
import review_joint_localize


def compare(s, values, contexts, neighbors, fun, positive):
    """Sum the four ordered terms of each literal neighbor difference."""
    blocks = review_joint_defect.apply(s)
    expected = defaultdict(Q)
    seen = set()
    for a, b, c in permutations(contexts):
        o = tuple(map(len, (a, b, c)))
        for i in a:
            d = len(neighbors[i] & b), len(neighbors[i] & c)
            seen.add((o, d))
            for hit in [True, False]:
                rows = (0, 1) if hit else (0,)
                events = b & neighbors[i] if hit else b - neighbors[i]
                for j, k in combinations(events, 2):
                    for mode in [0, 1]:
                        for r in rows:
                            for t in rows:
                                expected[o, d, hit, mode, r, t] += Q(
                                    100, len(s.aut) * len(a)
                                ) * fun(i, j, k, r, t, mode)
    assert seen == blocks.keys()
    checked = 0
    for (o, d), (matrices, slacks) in blocks.items():
        for hit, group in ((True, matrices), (False, [[[u]] for u in slacks])):
            for mode, matrix in enumerate(group):
                M = [
                    [sum(x * values[i] for i, x in row.items()) for row in line] for line in matrix
                ]
                for i, line in enumerate(M):
                    for j, val in enumerate(line):
                        target = expected[o, d, hit, mode, i, j]
                        assert val == target, (o, d, hit, mode, i, j, target, val)
                        checked += 1
                if positive:
                    assert M[0][0] >= 0
                    if hit:
                        assert M[1][1] >= 0 and M[0][0] * M[1][1] >= M[0][1] ** 2
    print(
        s.context_sizes,
        checked,
        "entries checked",
        "and PSD" if positive else "in formal space",
        flush=True,
    )


def check_positive(sizes, gram):
    data, s, coords = control_full.instance(sizes, gram)
    values = {i: Q(v, coords[0]) for i, v in coords.items()}
    for key, value in review_joint_localize.marks(data).items():
        if key[0] == "rect_mix":
            s.var(*key)
            values[s.ids[key]] = value
    G = data.G
    D = G[-1][-1]
    ctx = list(map(set, data.C))

    # Coefficients of S f_j directly in the formal event and state columns.
    def S(j):
        return {k: 2 * Q(x, G[k][k]) - 3 * int(k == j) for k, x in enumerate(G[j][:-1]) if x} | {
            -1: Q(-3 * G[j][j], D)
        }

    images = {j: S(j) for a in ctx for j in a}
    kernel = {}
    for a in ctx:
        for i in a:
            for j in a:
                h = (
                    sum(u * w * G[k][l] for k, u in images[i].items() for l, w in images[j].items())
                    / D
                )
                e = Q(G[i][j], D) - Q(G[i][i] * G[j][j], D * D)
                kernel[i, j] = h, (len(a) - 9) * e - h

    def inner(i, j, k, r, t, mode):
        alpha, beta = Q(G[j][i], G[j][j]), Q(G[k][i], G[k][k])
        return (
            alpha ** (r + t) * kernel[j, j][mode]
            + beta ** (r + t) * kernel[k, k][mode]
            - (alpha**r * beta**t + alpha**t * beta**r) * kernel[j, k][mode]
        )

    compare(s, values, ctx, data.E, inner, True)


def check_formal():
    d = v.Check()
    d.run()
    s = d.s
    for (o, side, edge, n), facts in d.pairs.items():
        row = s.views[o].pairs[(0, side), ((0, 1),) if edge else (), n]
        factor = Q(100, len(v.orders[o]) * o[0] * (o[1] if side else o[0] - 1))
        d.put(
            joint_covariance.moment(s, o, row),
            factor * sum(v.p[i] ** 2 for _, _, _, i, _, _ in facts),
        )
    for (o, deg), facts in d.roots.items():
        target = sum(
            100 * v.p[j] * v.ip(v.f[j], v.f[i]) for _, b, _, i in facts for j in v.N[i] & b
        )
        d.put(s.var("rect_mix", o, deg), target / (len(v.orders[o]) * o[0]))

    @lru_cache(1024)
    def image(y):
        return (
            sum((v.P(K, y).scale(2) for K in v.contexts), v.Vec())
            - y.scale(3)
            - v.P([31], y).scale(3)
        )

    def inner(i, j, k, r, t, mode):
        lines = [v.f[j] - v.f[k], v.P([j], v.f[i]) - v.P([k], v.f[i])]
        u, w = lines[r], lines[t]
        h = v.ip(image(u), image(w))
        if not mode:
            return h
        b = next(a for a in v.contexts if j in a)
        return (len(b) - 9) * v.ip(u - v.P([31], u), w) - h

    compare(s, d.values, v.contexts, v.N, inner, False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check_formal()
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check_positive(*case())
