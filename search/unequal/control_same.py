"""Verify the same-context pair Grams by summing individual witness vectors.

The split is also formed directly, before taking any inner products. The
indefinite Hermitian example tests identities only. Run with python3 -B -S.
"""

from collections import defaultdict
from itertools import combinations_with_replacement, permutations

import control
import control_endpoint
import joint_same


def direct(orders, neighbors, G, threshold):
    """Keep ordered endpoint pairs, even when no witness passes the cutoff."""
    vector, inner, psi, unit = control_endpoint.geometry(G)
    sums = {name: defaultdict(int) for name in ("full", "plus", "minus")}
    pairs = witnesses = empty = 0
    for A, T, B in orders:
        for y, z in permutations(T, 2):
            W = A & neighbors[y] & neighbors[z]
            D = B & (neighbors[y] | neighbors[z])
            active = [x for x in W if len(B & neighbors[x]) >= threshold]
            if not W or len(B) - len(D) < threshold:
                assert not active
                continue
            pairs += 1
            empty += int(not active)
            witnesses += len(active)
            columns = {name: defaultdict(list) for name in sums}

            def add(side, label, rows, columns=columns):
                for j, v in enumerate(rows):
                    columns["full"][side, label, j].extend(v)
                    if side in (1, 2):
                        key = (1, label, j)
                        sign = 1 if side == 1 else -1
                    elif j >= 6:
                        key = (3, label, 2 * (j // 2))
                        sign = 1 if j in (6, 8) else -1
                    else:
                        key = (3, label, j)
                        sign = 0
                    columns["plus"][key].extend(v)
                    if sign:
                        columns["minus"][key].extend(
                            (i, sign * r, sign * u) for i, r, u in v
                        )

            fy, fz = vector([y]), vector([z])
            for side, i, rows in [(1, y, [psi, fy, fz]), (2, z, [psi, fz, fy])]:
                add(side, (len(A & neighbors[i]), len(B & neighbors[i])), rows)
            for x in active:
                U, V = T & neighbors[x], B & neighbors[x]
                add(
                    3,
                    (len(U), len(V)),
                    [
                        psi,
                        vector([x]),
                        vector(U),
                        vector(V),
                        vector(T, x),
                        vector(B, x),
                        fy,
                        fz,
                        vector([y], x),
                        vector([z], x),
                    ],
                )
            for name, cols in columns.items():
                for (u, left), (w, right) in combinations_with_replacement(
                    cols.items(), 2
                ):
                    val = 10 * inner(left, right)
                    sums[name][u, w] += val
                    if u != w:
                        sums[name][w, u] += val
    return sums, unit * len(orders), pairs, witnesses, empty


def exact(d):
    return d


def flags(d):
    return d[0] >= 4, d[1] >= 4


def regroup(raw, group):
    def label(key):
        side, d, slot = key
        return side, group(d), slot

    truth = defaultdict(int)
    for (u, w), x in raw.items():
        truth[label(u), label(w)] += x
    return sorted({u for u, _ in truth}), truth


def check(s, values, contexts, neighbors, G, *, physical):
    orders = defaultdict(list)
    for p in permutations(map(set, contexts)):
        orders[tuple(map(len, p))].append(p)
    assert set(orders) == set(s.views)
    for threshold in (0, 4, 6):
        pairs = witnesses = empty = entries = blocks = 0
        for o, physical_orders in orders.items():
            raw, scale, n, k, missing = direct(physical_orders, neighbors, G, threshold)
            pairs += n
            witnesses += k
            empty += missing
            for group in (exact, flags):
                labels, matrix = joint_same.build(s, o, group, threshold)
                split = dict(joint_same.split(labels, matrix))
                assert set(split) == ({"plus", "minus"} if n else set())
                for name, block in [("full", matrix), *split.items()]:
                    keys, truth = regroup(raw[name], group)
                    info = o, threshold, group.__name__, name
                    if name == "full":
                        assert labels == keys, info
                    assert len(block) == len(keys), info
                    for i, u in enumerate(keys):
                        assert len(block[i]) == len(keys), info
                        for j, w in enumerate(keys):
                            val = sum(t * values[h] for h, t in block[i][j].items())
                            assert scale * val == values[0] * truth[u, w], (
                                info,
                                u,
                                w,
                                scale * val,
                                values[0] * truth[u, w],
                            )
                    if keys:
                        entries += len(keys) ** 2
                        blocks += 1
                        if physical:
                            control.psd_rank(
                                [[truth[u, w] for w in keys] for u in keys]
                            )
        print(
            s.context_sizes,
            "threshold",
            threshold,
            pairs,
            "ordered pairs,",
            empty,
            "without a qualifying witness,",
            witnesses,
            "witnesses,",
            entries,
            "entries,",
            blocks,
            "PSD checks" if physical else "formal matrices",
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        control_endpoint.positive(*case(), checker=check)
    control_endpoint.formal(checker=check)
