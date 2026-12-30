"""Rebuild witness-class Grams by direct sums over individual missing pairs.

The last example has a formal indefinite Hermitian form, including zero-amplitude
edges. Only the three physical examples are tested for positive semidefiniteness.
"""

from collections import defaultdict
from itertools import permutations
from math import lcm

import control
import joint_endpoint as endpoint
import unequal


def geometry(G):
    """Integer Gaussian arithmetic, with the state at the last index of G."""
    state = len(G) - 1
    den = lcm(*(G[x][x][0] for x in range(state)))
    one = G[state][state][0]
    assert all(G[x][x][1] == 0 for x in range(len(G)))

    def vector(side, project=None):
        if project is None:
            return [(x, den, 0) for x in side]
        result = []
        for x in side:
            re, im = G[x][project]
            scale = den // G[x][x][0]
            if re or im:
                result.append((x, scale * re, scale * im))
        return result

    def inner(left, right):
        z = 0
        for x, u, v in left:
            for y, t, w in right:
                r, s = G[x][y]
                z += r * (u * t + v * w) + s * (v * t - u * w)
        return z

    return vector, inner, vector([state]), den**2 * one


def direct(orders, neighbors, G):
    vector, inner, psi, unit = geometry(G)
    sums = defaultdict(int)
    pairs = witnesses = 0
    for A, B, C in orders:
        for i in B:
            for v in C - neighbors[i]:
                pairs += 1
                columns = defaultdict(list)

                def append(side, d, values, columns=columns):
                    for k, entries in enumerate(values):
                        columns[side, d, k].extend(entries)

                fi, fv = vector([i]), vector([v])
                append(1, (len(A & neighbors[i]), len(C & neighbors[i])), [psi, fi])
                append(2, (len(A & neighbors[v]), len(B & neighbors[v])), [psi, fv])
                for x in A & neighbors[i] & neighbors[v]:
                    witnesses += 1
                    S, T = B & neighbors[x], C & neighbors[x]
                    append(
                        3,
                        (len(S), len(T)),
                        [
                            psi,
                            vector([x]),
                            vector(S),
                            vector(T),
                            vector(B, x),
                            vector(C, x),
                            fi,
                            fv,
                            vector([i], x),
                            vector([v], x),
                        ],
                    )
                for u, left in columns.items():
                    for w, right in columns.items():
                        sums[u, w] += 10 * inner(left, right)
    return sums, unit * len(orders), pairs, witnesses


def check(s, values, contexts, neighbors, G, *, physical):
    orders = defaultdict(list)
    for p in permutations(map(set, contexts)):
        orders[tuple(map(len, p))].append(p)
    assert set(orders) == set(s.views)
    equations = 0
    for key, row in endpoint.balances(s):
        assert sum(t * values[h] for h, t in row.items()) == 0, key
        equations += 1
    print(s.context_sizes, equations, "root balance identities")
    entries = blocks = pairs = witnesses = 0
    for o, permutations_at_size in orders.items():
        raw, scale, n, k = direct(permutations_at_size, neighbors, G)
        pairs += n
        witnesses += k
        for group in (
            lambda d: d,
            lambda d: 0,
            lambda d: min(d) == 2,
            lambda d: (d[0] == 2, d[1] == 2),
        ):
            labels, matrix = endpoint.build(s, o, group)

            def label(key, group=group):
                side, degrees, slot = key
                return side, group(degrees), slot

            truth = defaultdict(int)
            for (u, w), x in raw.items():
                truth[label(u), label(w)] += x
            assert labels == sorted({u for u, _ in truth})
            assert len(matrix) == len(labels) and all(
                len(row) == len(labels) for row in matrix
            )
            for i, u in enumerate(labels):
                for j, w in enumerate(labels):
                    val = sum(t * values[h] for h, t in matrix[i][j].items())
                    assert scale * val == values[0] * truth[u, w], (
                        o,
                        u,
                        w,
                        val,
                        truth[u, w],
                        scale,
                    )
                    entries += 1
            if physical:
                control.psd_rank([[truth[u, w] for w in labels] for u in labels])
            blocks += 1
    print(
        s.context_sizes,
        pairs,
        "missing pairs,",
        witnesses,
        "witnesses,",
        entries,
        "entries,",
        blocks,
        "PSD checks" if physical else "formal matrices",
        flush=True,
    )


def positive(sizes, gram, checker=check):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    G = [[(r, 0) for r in row] for row in named.data.G]
    checker(s, values, named.data.C, named.data.E, G, physical=True)


def formal(checker=check):
    import review_joint as v

    d = v.Check()
    d.run()
    checker(d.s, d.values, v.contexts, v.N, v.G, physical=False)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        positive(*case())
    formal()
