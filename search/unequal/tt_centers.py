"""The exceptional (2²,3⁷,4) pair with no four-cycle or low-high edge."""

from itertools import combinations, combinations_with_replacement

from edge_28 import System


def problem(order, stage, equal):
    """Classify the two stars at the degree-four events."""
    adj = int(stage != 0)

    def ok(k, L):
        d, high, mark = k
        n0 = sum(cell[0] == 4 for cell in L)
        n1 = sum(cell[1] == 1 for cell in L)
        if d == 4:
            return n0 == adj and n1 == 4 - adj
        if stage == 0:
            return n0 == high and n1 == 1 - mark
        if high:
            if n0 != 1 or n1 != 0 or sum(cell[0] == 2 for cell in L) != mark:
                return False
            return stage == 2 or all(cell[0] == 4 or cell[2] == mark for cell in L)
        if n0 != 0 or n1 != 1:
            return False
        wing = next(cell[2] for cell in L if cell[1])
        if stage == 1:
            return wing == mark
        return wing == 2 * int(d == 2) and sum(cell[0] == 2 for cell in L) == mark

    system = System()
    eq, pos = system.eq, system.pos
    for side in range(1 if equal else 2):
        rev = 0 if equal else 1 - side
        p, q = order[side], order[rev]
        eq["total", side][0] = -9
        for d, supply in p.items():
            for t0 in combinations_with_replacement(sorted(q), d[0]):
                if any(t0.count(e) > q[e] for e in q) or not ok(d, t0):
                    continue
                a = side, d, t0
                n = system.var()
                eq["total", side][n] = 1
                pos["cap", side, d][n] = -23425
                pos["cap", side, d][0] = {1: 8433, 2: 19881}.get(d[0], 23425) * supply
                pos["single", a][n] = 1
                eq["unit", n][n] = -1
                eq["inc", n][n] = 1
                for e, m in q.items():
                    eq["incnum", n, e][n] = -t0.count(e)
                    eq["colcount", n, e][n] = -m
                    pos["neigh", side, e][0] = e[0] * m
                    eq["paths", n, e][n] = -t0.count(e) * (e[0] - 1)
                g = {(None, d): 1}
                for f, m in p.items():
                    if m == (f == d):
                        continue
                    eq["count", n, f][n] = -m + int(f == d)
                    for s in range(2):
                        for S in combinations(t0, s):
                            if ((4, 0, 0) in S) != bool(
                                (d[1] or (d[0] == 4 and adj)) and (f[1] or (f[0] == 4 and adj))
                            ):
                                continue
                            g[S, f] = m - int(d == f)
                flux = [{} for _ in g]
                M = []
                for i, (S, f) in enumerate(g):
                    y = n if i == 0 else system.var()
                    M.append(y)
                    if i:
                        eq["count", n, f][y] = 1
                        for e in q:
                            eq["paths", n, e][y] = S.count(e)
                            if e in S:
                                eq["share", n, i, e][y] = -S.count(e)
                    eq["degree", n, i][y] = -f[0]
                W = sum(p.values()) - 1 - sum(e[0] - 1 for e in t0)
                eq["wall", n][n] = -W
                for i, (S, f) in enumerate(g):
                    if i and not S:
                        eq["wall", n][M[i]] = 1
                    if i:
                        pos["inside", n, i][M[i]] = W - 1 + len(S)
                for e, nq in q.items():
                    for inc in range(2):
                        if inc > t0.count(e) or 1 - inc > nq - t0.count(e):
                            continue
                        allowed = [
                            i
                            for i, (S, f) in enumerate(g)
                            if i and ((e in S) if inc else (len(S) < f[0]))
                        ]
                        for idx in combinations_with_replacement(allowed, e[0] - inc):
                            c = (inc,) + tuple(idx.count(i) for i in range(1, len(g)))
                            if any(j > m for j, m in zip(c, g.values())):
                                continue
                            other = tuple(sorted(f for j, (S, f) in zip(c, g) for _ in range(j)))
                            if any(other.count(f) > m for f, m in p.items()) or not ok(e, other):
                                continue
                            if any(
                                sum(j * S.count(r) for j, (S, f) in zip(c, g) if S)
                                > t0.count(r) * (r[0] - 1)
                                for r in t0
                            ):
                                continue
                            if not inc and any(
                                sum(j * int(S == (r,)) for j, (S, f) in zip(c, g)) > t0.count(r)
                                for r in t0
                            ):
                                continue
                            cw = sum(j for j, (S, f) in zip(c, g) if S == ())
                            if cw > W:
                                continue
                            paths = []
                            for j, (S, f) in zip(c, g):
                                if j and S:
                                    t = list(S)
                                    if inc:
                                        t.remove(e)
                                    paths.extend(
                                        [
                                            (f, r) if side == 0 else (r, f)
                                            for _ in range(j)
                                            for r in t
                                        ]
                                    )
                            paths = tuple(sorted(paths))
                            b = rev, e, other
                            u, z, energy = system.var(), system.var(), system.var()
                            eq["colcount", n, e][u] = 1
                            eq["incnum", n, e][u] = inc
                            eq["unit", n][z] = 1
                            eq["inc", n][z] = inc
                            if equal:
                                k = (a, b, paths)
                                k0 = (b, a, tuple(sorted((r, f) for f, r in paths)))
                                if k != k0:
                                    eq["cross", inc, min(k, k0)][z] = 1 if k < k0 else -1
                            else:
                                key = "cross", min(a, b), max(a, b), inc, paths
                                eq[key][z] = 1 if a < b else -1
                            pos["neigh", side, e][u] = -inc
                            pos["sum", rev, e][u] = inc
                            pos["single", b][energy] = -1
                            system.energy(u, 1, {z: 1}, energy)
                            for i, (S, f) in enumerate(g):
                                if c[i]:
                                    flux[i][z] = c[i]
                                    if i:
                                        pos["inside", n, i][u] = -c[i] * (cw - int(S == ()))
                                    eq["degree", n, i][u] = c[i]
                                    if i and inc:
                                        eq["share", n, i, e][u] = c[i]
                for i, (_, f) in enumerate(g):
                    energy = system.var()
                    pos["sum", side, f][energy] = -1
                    system.energy(M[i], 1, flux[i], energy)
    return system


def apart(miss):
    p = {(4, 0, 0): 1, (3, 1, 0): 4, (3, 0, 0): 3, (2, 0, 0): 2}
    d, h = miss
    p[d, h, 0] -= 1
    p[d, h, 1] = 1
    return p


def adjacent(x, y):
    p = {(4, 0, 0): 1}
    for t, m in enumerate(y):
        if m:
            p[3, 1, t] = m
    for t, m in enumerate(x):
        if m * t:
            p[2, 0, t] = m * t
        if m * (2 - t):
            p[3, 0, t] = m * (2 - t)
    return p


def paired(k):
    p = {
        (4, 0, 0): 1,
        (3, 1, 0): 2,
        (3, 1, 2): 1,
        (2, 0, 0): 2 - k,
        (2, 0, 1): k,
        (3, 0, 0): 2 + k,
        (3, 0, 1): 2 - k,
    }
    return {K: v for K, v in p.items() if v}


def cases():
    for x, y in combinations_with_replacement([(2, 0), (3, 0), (3, 1)], 2):
        if x[1] == y[1]:
            yield "apart" + str((x, y)), problem([apart(x), apart(y)], 0, x == y)
    for x, y in combinations_with_replacement([(1, 2, 0), (2, 0, 1)], 2):
        if x == (1, 2, 0):
            yield "adj" + str((x, y)), problem([adjacent(x, y), adjacent(y, x)], 1, x == y)
    for k in (0, 1):
        yield f"paired{k}", problem([paired(k)] * 2, 2, True)
