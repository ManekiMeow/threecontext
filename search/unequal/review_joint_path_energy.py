"""Independent exact complex identity checks for the path-energy conditions.

Use the entries of the fixed formal Gram directly, including their phases.
The Gram is indefinite. The check concerns identities, not feasibility.
"""

from collections import defaultdict
from fractions import Fraction as Q

import joint_path_energy as energy
import review_joint as v


def direct(o):
    a, b, c = o
    paths = defaultdict(lambda: [Q(0) for _ in range(7)])
    moments = defaultdict(Q)
    matrices = defaultdict(Q)
    scatter = defaultdict(Q)
    complex_terms = 0
    for A, B, C in v.orders[o]:
        for y in B:
            for z in C:
                common = A & v.N[y] & v.N[z]
                if not common:
                    continue
                ends = [
                    (min(4, len(v.N[i] & D)), min(4, len(v.N[i] & A))) for i, D in ((y, C), (z, B))
                ]
                label = (*sorted(ends), len(common)) if b == c else (*ends, len(common))
                for i in common:
                    # v.G is 100 times the raw Gram of the weighted events.
                    T = Q(v.G[i][i][0], 10)
                    u, w = [Q(v.G[i][y][k] + v.G[i][z][k], 10) for k in (0, 1)]
                    complex_terms += int(bool(w))
                    norm = u * u + w * w
                    for k, x in enumerate((1, T, u, norm / T, norm, T * u, T * T)):
                        paths[label][k] += x * Q(1, b * c * len(v.orders[o]))
                    for side, d in enumerate(ends):
                        moments[0 if b == c else side, d] += T * T / len(v.orders[o])
                    # Form the weighted Gram of 1 and q/T in real coordinates.
                    cols = [(1, 0), (u / T, w / T)]
                    weights = [10 - 9 * T]
                    if a == 10:
                        weights.append(9000 * T - 2431)
                    for k, s in enumerate(weights):
                        assert s >= 0
                        for side, (end, other) in enumerate(((z, C), (y, B))):
                            deg = len(v.N[i] & other)
                            r0, r1 = (Q(x, 10) for x in v.G[i][end])
                            norm2 = (r0 - T / deg) ** 2 + r1**2
                            key = (0 if b == c else side, ends[side], k)
                            scatter[key] += s * norm2 / (T * len(v.orders[o]))
                        for r, (x1, y1) in enumerate(cols):
                            for j, (x2, y2) in enumerate(cols):
                                matrices[label, k, r, j] += (
                                    s * T * (x1 * x2 + y1 * y2) / (b * c * len(v.orders[o]))
                                )
    assert complex_terms > 0
    return paths, moments, matrices, scatter


def slope_check(d, o):
    _, b, c = o
    samples = defaultdict(list)
    for A, B, C in v.orders[o]:
        # Visit each actual edge once per physical order, including both
        # endpoint types even when the two sizes coincide.
        for side, (end, other) in enumerate(((B, C), (C, B))):
            for y in end:
                degree = (min(4, len(v.N[y] & other)), min(4, len(v.N[y] & A)))
                label = (0 if b == c else side, degree)
                for i in v.N[y] & A:
                    T = Q(v.G[i][i][0], 10)
                    amp = tuple(Q(f, 10) for f in v.G[i][y])
                    samples[label].append((len(v.N[i] & other), ((1, 0), (T, 0), amp)))
    seen = set()
    total = 0
    for (side, degree, k), block in energy.slopes(d.s, o):
        label = side, degree
        degrees = [h for h, _ in samples[label]]
        assert k in (min(degrees), max(degrees)), (o, label, k, degrees)
        seen.add((label, k))
        for a, row in enumerate(block):
            for j, entry in enumerate(row):
                want = sum(
                    abs(h - k) * (cols[a][0] * cols[j][0] + cols[a][1] * cols[j][1])
                    for h, cols in samples[label]
                )
                assert d.val(entry) == Q(want, len(v.orders[o])), (
                    o,
                    label,
                    k,
                    a,
                    j,
                    d.val(entry),
                    want,
                )
                total += 1
    for label, edges in samples.items():
        lo = min(h for h, _ in edges)
        hi = max(h for h, _ in edges)
        if lo != hi:
            assert (label, lo) in seen and (label, hi) in seen, (o, label)
    return total


def check(d, o):
    paths, moments, matrices, scatter = direct(o)
    counts = (len(paths), len(moments), len(matrices), len(scatter))
    for label, fields in energy.rows(d.s, o):
        observed = [d.val(f) for f in fields]
        assert observed == paths.pop(label), (o, label, observed)
        for k, M in enumerate(energy.blocks(fields, floor=o[0] == 10)):
            for i, row in enumerate(M):
                for j, u in enumerate(row):
                    assert d.val(u) == matrices.pop((label, k, i, j)), (o, label, k, i, j)
    for key, left, right in energy.balances(d.s, o):
        # Both formulas must agree with the physical count over labeled paths.
        assert d.val(left) == moments.pop(key) == d.val(right), (o, key)
    for key, scale, row in energy.scatter(d.s, o):
        target = scale * scatter.pop(key)
        assert scale > 0 and d.val(row) == target, (o, key, d.val(row), target)
    assert not paths and not moments and not matrices and not scatter
    return (*counts, slope_check(d, o))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    d = v.Check()
    d.run()
    # Set rectangle covariances by direct summation over the partner lines.
    for (o, deg), roots in d.roots.items():
        total = sum(v.G[j][j][0] * v.G[i][j][0] for _, B, _, i in roots for j in v.N[i] & B)
        d.put(d.s.var("rect_mix", o, deg), Q(total, 100 * o[0] * len(v.orders[o])))
    n = len(d.s.eq)
    counts = [check(d, o) for o in sorted(d.s.views) if o[1] <= o[2]]
    energy.apply(d.s)
    print("path classes, endpoint balances, matrix entries, scatter rows, slope entries", counts)
    assert len(d.s.eq) == n + sum(q[1] for q in counts)
    assert all(not d.val(row) for row in d.s.eq[n:])
