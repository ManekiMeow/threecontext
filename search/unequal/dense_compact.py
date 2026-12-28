"""Compact reflected-flow test for support degrees between two tens."""

from itertools import combinations_with_replacement, product

from edge_28 import System


def problem(order, level=1, extra=True, *, split=False):
    """order contains two degree-count dictionaries. Level 1 splits
    each root degree by the sum of neighboring degree deviations.
    """
    if split and (not level or list(order) != [{4: 3, 5: 7}] * 2):
        raise ValueError("the internal-degree split requires three fours and seven fives")
    system = System()
    eq, pos = system.eq, system.pos

    for side in range(2):
        rev = 1 - side
        p, q = order[side], order[rev]
        eq["total", side][0] = -9
        for d, supply in p.items():
            opts = {}
            for t in combinations_with_replacement(q, d):
                if any(t.count(e) > q[e] for e in q):
                    continue
                h = sum(5 - e for e in t)
                opts.setdefault(h if level else 0, []).append(t)
            for h, lists in opts.items():
                n = system.var()
                eq["total", side][n] = 1
                coeff, div = (d - 1) * (10 - d), 3 * (d + 2)
                if d <= 4:
                    coeff, div = {1: (9, 25), 2: (19881, 23425)}.get(d, (1, 1))
                pos["cap", side, d][n] = -div
                pos["cap", side, d][0] = coeff * supply
                pos["single", side, d, h][n] = 1
                eq["unit", n][n] = -1
                eq["inc", n][n] = 1
                eq["d", n][n] = -d
                if level:
                    eq["h", n][n] = -h
                # Groups exclude the root and record common count and degree.
                G = []
                for f, m in p.items():
                    if m == (f == d):
                        continue
                    eq["count", n, f][n] = -m + int(f == d)
                    for s in range(max(0, d + f - 10), min(d, f) - int(d == f) + 1):
                        for r in range(max(0, s - d + h), min(s, h) + 1) if split else (0,):
                            M = system.var()
                            G.append((s, f, r, M))
                            eq["count", n, f][M] = 1
                            eq["deg", M][M] = -f
                            eq["share", M][M] = -s
                            if split:
                                eq["low", M][M] = -r
                            # the other row can have f-s further contacts only outside the root's list.
                            for k, rem in [(4, 3 - h), (5, 7 - d + h)] if split else []:
                                pos["free", M, k][M] = rem
                flux = [{} for _ in G]
                for e, columns in q.items():
                    pos["neigh", side, e][0] = e * columns
                    eq["cc", n, e][n] = -columns
                    for inc, t2 in product(range(2), combinations_with_replacement(p, e)):
                        if (
                            any(t2.count(r) > p[r] for r in p)
                            or t2.count(d) < inc
                            or supply - t2.count(d) < 1 - inc
                        ):
                            continue
                        h2 = sum(5 - r for r in t2) if level else 0
                        if not any(
                            t.count(e) >= inc and columns - t.count(e) >= 1 - inc for t in lists
                        ):
                            continue
                        a = e - inc
                        u, z, b = [system.var() for _ in range(3)]
                        eq["cc", n, e][u] = 1
                        eq["d", n][u] = inc
                        if level:
                            eq["h", n][u] = (5 - e) * inc
                        eq["unit", n][z] = 1
                        eq["inc", n][z] = inc
                        pos["single", rev, e, h2][b] = -1
                        pos["sum", rev, e][u] = inc
                        pos["neigh", side, e][u] = -inc
                        system.energy(u, 1, {z: 1}, b)
                        K = (d, e, h, h2, inc) if side == 0 else (e, d, h2, h, inc)
                        eq["cross", K][z] = 1 - 2 * side
                        if a == 0:
                            continue
                        # For each degree represented among the column's other
                        # neighbors, sample one uniformly. This partitions the
                        # three column moments according to that row's group.
                        for f0 in p:
                            if t2.count(f0) > inc * int(f0 == d):
                                for V in [u, z, b]:
                                    eq["others", V, f0][V] = -1
                        for i, (s, f, r, M) in enumerate(G):
                            if s < inc or f - s < 1 - inc or t2.count(f) <= inc * int(f == d):
                                continue
                            if split and (r if e == 4 else s - r) == 0 and inc:
                                continue
                            if (
                                split
                                and not inc
                                and ((e == 4 and h == 3) or (e == 5 and d - h == 7))
                            ):
                                continue
                            j, k, energy = [system.var() for _ in range(3)]
                            for V, T in zip((u, z, b), (j, k, energy)):
                                eq["others", V, f][T] = 1
                            # Convert the sampled moments to sums over neighbors.
                            factor = t2.count(f) - inc * int(f == d)
                            eq["deg", M][j] = factor
                            eq["share", M][j] = inc * factor
                            if split:
                                eq["low", M][j] = inc * factor * (e == 4)
                                pos["free", M, e][j] = -(1 - inc) * factor
                                for bdeg, nshare in [(4, r), (5, s - r)]:
                                    key = (bdeg, f) if not side else (f, bdeg)
                                    eq["p3", K, key][k] = (
                                        (1 - 2 * side) * (nshare - inc * (e == bdeg)) * factor
                                    )
                            else:
                                eq["p3", K][k] = (1 - 2 * side) * (s - inc) * factor
                            flux[i][k] = factor
                            system.energy(j, 1, {k: 1}, energy)
                for i, (s, f, r, M) in enumerate(G):
                    E = system.var()
                    pos["sum", side, f][E] = -1
                    system.energy(M, 1, flux[i], E)
                # The root contributes exactly n because its incident flux is -1.
                pos["sum", side, d][n] = -1
    return sector(system, order) if extra else system


def sector(s, Q):
    # Tangent at z/2, in terms of the total incident weight y.
    # 3 (6+z)^2 w <= 12 z^2 + (108 -12z-z²)y.
    for side in range(2):
        rev = 1 - side
        for d, m in Q[side].items():
            for z in range(2 * d - 2, 2 * d + 1):
                k = ("sector", side, d, z)
                s.pos[k][0] = 12 * z * z * m
                for j, v in s.pos["cap", side, d].items():
                    if j:
                        s.pos[k][j] = -3 * (6 + z) ** 2
                for j, v in s.pos["neigh", rev, d].items():
                    if j:
                        s.pos[k][j] = (-v) * (108 - 12 * z - z * z)
    return s
