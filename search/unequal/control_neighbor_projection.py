"""Direct vector control of all neighbor-projection products."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations

import joint_density
import joint_incidence
import joint_neighbor_projection
import joint_quotient
import joint_spectral
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    refined_h33,
    second_projections,
)
from control_incidence import assignment_incidence
from control_joint import assignment_joint_density, verify
from control_quotient import assignment_quotient
from control_spectral import spectral_values
from unequal import build


def compare(s, data, values, mode, threshold, quotient):
    G, E, L = data.G, data.E, data.L
    shapes = data.sizes
    all_keys, samples = set(), []
    for order in s.aut:
        ctx = tuple(data.C[i] for i in order)
        members = defaultdict(list)
        for side, c in enumerate(ctx):
            for i in c:
                d = tuple(
                    len(E[i].intersection(t)) for x, t in enumerate(ctx) if x != side
                )
                if mode == "side":
                    d = tuple(max(2, min(k, 4)) for k in d)
                if threshold is not None:
                    d = tuple(int(k >= threshold) for k in d)
                members[side, d].append(i)
        all_keys.update(members)
        samples.append((ctx, members))
    keys = [u for x in range(3) for u in sorted(k for k in all_keys if k[0] == x)[:-1]]
    start = len(s.blocks)
    joint_neighbor_projection.apply(s, mode, threshold=threshold, quotient=quotient)
    expected = Counter()
    for ctx, members in samples:
        vectors = {None: [(-1, L)]}
        for u in keys:
            v = members[u]
            vectors[u] = [(j, L) for j in v]
            for x, T in enumerate(ctx):
                if u[0] == x:
                    continue
                vectors["N", u, x] = [(j, L * len(E[j].intersection(v))) for j in T]
                vectors["P", u, x] = [
                    (j, (L // G[j][j]) * sum(G[j][i] for i in v)) for j in T
                ]

        @cache
        def dot(u, v, vectors=vectors):
            return sum(a * b * G[i][j] for i, a in vectors[u] for j, b in vectors[v])

        seen = set()
        count = 0
        for num in (1, 2):
            for targets in combinations(range(3), num):
                label = tuple(sorted(shapes[x] for x in targets))
                if label in seen:
                    continue
                seen.add(label)
                neighbors = [
                    ("N", u, y)
                    for u in keys
                    for y in range(3)
                    if y != u[0] and u[0] not in targets
                ]
                proj = [
                    ("P", u, x)
                    for u in keys
                    for x in targets
                    if x != u[0] and (quotient or u[0] not in targets)
                ]
                if not neighbors or not proj:
                    continue
                columns = [None, *keys, *neighbors, *proj]
                for i, u in enumerate(columns):
                    for j, v in enumerate(columns):
                        expected[count, i, j] += 100 * dot(u, v)
                count += 1
        assert count == len(s.blocks) - start
        dot.cache_clear()

    scale = len(s.aut) * L**2 * G[-1][-1]
    entries = 0
    for k, block in enumerate(s.blocks[start:]):
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                z = sum(values[t] * x for t, x in form.items())
                assert z * scale == values[0] * expected[k, i, j], (
                    shapes,
                    mode,
                    threshold,
                    quotient,
                    k,
                    i,
                    j,
                )
                entries += 1
    assert entries == len(expected)
    return entries


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    matrices = second_projections(data, orders, s)
    values, _ = assignment(named, orders, s, matrices)
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    joint_density.apply(s)
    joint_spectral.apply(s)
    joint_incidence.apply(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s, values[0]))
    assignment_incidence(s, data, values)
    for mode in ("full", "side"):
        start = len(s.blocks)
        joint_quotient.apply(s, mode)
        assignment_quotient(s, data, orders, values, start, mode)
        counts = [
            compare(s, data, values, mode, t, q)
            for t in (None, 4)
            for q in (False, True)
        ]
        print(sizes, mode, "neighbor projection entries", counts, flush=True)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
