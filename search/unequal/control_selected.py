"""Recompute the signed Gram contributions using marked matching endpoints."""

from collections import Counter
from itertools import permutations

import joint_selected
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_full import instance
from control_harmonic import match


def matching(level, B, L, R):
    """Matchings through z by choosing its partner first."""
    result = Counter()
    for z in B:
        result[int(z in L) + 2 * int(z in R)] += 1
    counts = tuple(result[i] for i in range(4))
    signed = {}
    for z in B:
        m = int(z in L) + 2 * int(z in R)
        v = counts[3 - m]
        if not v:
            signed[z] = 0
            continue
        rest = list(counts)
        rest[m] -= 1
        rest[3 - m] -= 1
        signed[z] = (v if m in (0, 3) else -v) * match(level - 1, tuple(rest))
    assert sum(signed.values()) == 2 * level * match(level, counts)
    return match(level, counts), signed


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    E = data.E
    levels = (1, 2, 3)
    direct = Counter()
    for perm in permutations(range(3)):
        o = tuple(sizes[k] for k in perm)
        if o[0] > o[2]:
            continue
        A, B, C = [set(data.C[k]) for k in perm]
        columns = {}
        for side, source, other in [(0, A, C), (1, C, A)]:
            for x in source:
                L, U = E[x] & B, E[x] & other
                fixed = (
                    data.vec([data.state]),
                    data.vec([x]),
                    data.vec(L),
                    data.vec(U),
                    data.vec(B, root=x),
                )
                at = {
                    z: (
                        data.vec([z]) if z in L else [],
                        data.vec([z], root=x) if z in L else [],
                        data.vec([z]),
                    )
                    for z in B
                }
                columns[x] = (side, (len(L), len(U))), fixed, at
        for x, (l, X, P) in columns.items():
            for y, (r, Y, Q) in columns.items():
                if l > r:
                    continue
                for level in levels:
                    w, h = matching(level, B, E[x], E[y])

                    def add(i, j, u, v, f):
                        if f and u and v:
                            direct[o, level, (l[0], l[1], i), (r[0], r[1], j)] += (
                                f * data.x(u, v)
                            )

                    for i, u in enumerate(X):
                        for j, v in enumerate(Y):
                            add(i, j, u, v, w)
                    for z, f in h.items():
                        if not f:
                            continue
                        for i, u in enumerate(P[z], 5):
                            for j, v in enumerate(Y):
                                add(i, j, u, v, f)
                            for j, v in enumerate(Q[z], 5):
                                add(i, j, u, v, f)
                        for i, u in enumerate(X):
                            for j, v in enumerate(Q[z], 5):
                                add(i, j, u, v, f)
    count = matrices = 0
    for o in s.views:
        if o[0] > o[2]:
            continue
        for level in levels:
            labels, block = joint_selected.build(s, o, level)
            assert all(
                (L in labels and R in labels)
                for (order, k, L, R), v in direct.items()
                if order == o and level == k and v
            )
            actual = []
            for i, L in enumerate(labels):
                row = []
                for j, R in enumerate(labels):
                    val = sum(values[k] * v for k, v in block[i][j].items())
                    assert (
                        data.unit * len(s.aut) * val
                        == values[0] * direct[o, level, min(L, R), max(L, R)]
                    ), (o, level, L, R)
                    row.append(val)
                    count += 1
                actual.append(row)
            if actual:
                psd_rank(actual)
                matrices += 1
    print(sizes, matrices, "PSD matrices", count, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
