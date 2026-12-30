"""Direct controls of the joint_hub columns at individual center events.

The Hermitian fixture is indefinite and tests identities only.
"""

from collections import defaultdict
from itertools import permutations

import control
import control_endpoint
import joint_hub


def direct(orders, neighbors, G):
    """Sum the full Gram at each x, before grouping degrees or removing global sums."""
    vector, inner, psi, unit = control_endpoint.geometry(G)
    raw = defaultdict(int)
    centers = 0
    for A, B, C in orders:
        for x in A:
            centers += 1
            fx = vector([x])
            S, T = B & neighbors[x], C & neighbors[x]
            columns = defaultdict(list)

            def add(side, label, rows, columns=columns):
                for slot, terms in enumerate(rows):
                    columns[side, label, slot].extend(terms)

            add(0, (len(S), len(T)), [psi, fx, vector(S), vector(T)])
            for side, source, other in [(1, B, C), (2, C, B)]:
                for y in source:
                    U, V = A & neighbors[y], other & neighbors[y]
                    h = len(U), len(V)
                    rows = [psi, vector([y]), vector(U), vector(V), fx]
                    add(side + 2, h, rows)
                    if x in U:
                        add(side, h, rows + [vector([x], y)])

            for u, left in columns.items():
                for w, right in columns.items():
                    raw[u, w] += 10 * inner(left, right)
    return raw, unit * len(orders), centers


def regroup(raw, group, global_sums):
    """Keep the exact center degree and sum terminal columns by the target classes."""

    def label(key):
        side, degrees, slot = key
        return side, group(degrees) if side else degrees, slot

    truth = defaultdict(int)
    for (u, w), x in raw.items():
        if global_sums or max(u[0], w[0]) <= 2:
            truth[label(u), label(w)] += x
    return truth


def exact(d):
    return d


def flags(d):
    return d[0] >= 4, d[1] >= 4


def check(s, values, contexts, neighbors, G, *, physical):
    orders = defaultdict(list)
    for p in permutations(map(set, contexts)):
        orders[tuple(map(len, p))].append(p)
    assert set(orders) == set(s.views)
    entries = blocks = centers = tested = identities = 0
    for o, permutations_at_size in orders.items():
        raw, scale, n = direct(permutations_at_size, neighbors, G)
        centers += n
        for group in (exact, flags):
            for global_sums in (False, True):
                truth = regroup(raw, group, global_sums)
                labels, matrix = joint_hub.build(s, o, group=group, global_sums=global_sums)
                assert sorted(labels) == sorted({u for u, _ in truth})
                assert len(matrix) == len(labels) and all(len(row) == len(labels) for row in matrix)
                for i, u in enumerate(labels):
                    for j, w in enumerate(labels):
                        val = sum(t * values[h] for h, t in matrix[i][j].items())
                        assert scale * val == values[0] * truth[u, w], (
                            o,
                            group.__name__,
                            global_sums,
                            u,
                            w,
                            val,
                            truth[u, w],
                            scale,
                        )
                for key, form in joint_hub.relations(labels, matrix):
                    assert sum(t * values[h] for h, t in form.items()) == 0, (o, key)
                    identities += 1
                entries += len(labels) ** 2
                blocks += 1
                if physical:
                    control.psd_rank([[truth[u, w] for w in labels] for u in labels])
                    tested += 1
    print(
        s.context_sizes,
        centers,
        "centers,",
        entries,
        "entries,",
        blocks,
        "matrices,",
        tested,
        "PSD checks,",
        identities,
        "identities",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        control_endpoint.positive(*case(), checker=check)
    control_endpoint.formal(checker=check)
