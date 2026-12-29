"""Reflected-flow certificates for 29 edges between two positive tens."""

import gzip
import json
import sys
from itertools import combinations, combinations_with_replacement, product
from math import isqrt
from pathlib import Path

import tt_centers
from edge_28 import System
from four_cycle import verify
from tt_29 import problem as base_problem

FILE = Path(__file__).with_suffix(".json.gz")

P = [{2: 1, 3: 9}, {2: 2, 3: 7, 4: 1}, {2: 3, 3: 6, 5: 1}, {2: 3, 3: 5, 4: 2}, {1: 1, 3: 8, 4: 1}]

# Threshold on the number of four-cycles.
LIMIT = {(0, 1): 4, (0, 3): 3, (0, 4): 1, (1, 1): 4}


def base(i, j):
    s = base_problem([P[i], P[j]])
    if (i, j) in LIMIT:
        for side in range(2):
            row = s.pos["lower", side]
            row[0] = -LIMIT[i, j] - int((i, j, side) == (0, 1, 0))
            for n in s.eq["total", side]:
                if not n:
                    continue
                for m, k in s.eq["paths", n].items():
                    if m != n:
                        row[m] = k * (k - 1) // 2
    return s


def compress(s, weights):
    # Store only dual entries on scalars and the group energy cones.
    # Column cones are recovered deterministically from the linear residual.
    k = len(weights) - 3 * len(s.soc)
    head = weights[:k]
    for cone in s.soc:
        if not column(cone):
            head += weights[k : k + 3]
        k += 3
    return head


def column(cone):
    u, e = cone[0]
    return e == u + 2 and cone[2] == {u + 1: 2}


def recover(s, head):
    lin = [row for block in (s.eq, s.pos) for row in block.values() if any(row.values())]
    n = len(lin)
    result = head[:n]
    missing = []
    rows = lin
    for cone in s.soc:
        if column(cone):
            missing.append((len(result), next(iter(cone[0]))))
            result.extend([0] * 3)
        else:
            result.extend(head[n : n + 3])
            n += 3
        rows.extend(cone)
    if n != len(head):
        raise ValueError("dual length")
    lhs = [0] * s.size
    for r, w in zip(rows, result, strict=True):
        if w:
            for j, v in r.items():
                lhs[j] += w * v
    for i, j in missing:
        a, b, c = lhs[j : j + 3]
        u = (c - a) // 2
        v = (-b) // 2
        t = max((-a - c) // 2, isqrt(u * u + v * v) + 1)
        result[i : i + 3] = [t, u, v]
    return result


def certificate(s):
    w = s.certify()
    head = compress(s, w)
    try:
        s.certify(recover(s, head))
    except ValueError:
        return [False, w]
    return [True, head]


def check(s, data):
    compact, head = data
    return s.certify(recover(s, head) if compact else head)


def cycles(order, cycle_count, equal=False, fixed=(None, None), high=False, cycle=None):
    """Use a fixed four-cycle count cycle_count. Optionally prescribe unique-degree
    labels, require the first high row to see a low one, or specify both
    degree pairs on the unique four-cycle.
    """

    def ok(side, d, t0):
        if high and side == 0 and d == 4 and 2 not in t0:
            return False
        F = fixed[side]
        if F and d == F[0] and t0 != F[1]:
            return False
        F = fixed[1 - side]
        if F:
            e, L = F
            if (e in t0 and d not in L) or (e not in t0 and L.count(d) == order[side][d]):
                return False
        return True

    system = System()
    eq, pos = system.eq, system.pos
    for side in range(1 if equal else 2):
        rev = 0 if equal else 1 - side
        p, q = order[side], order[rev]
        eq["total", side][0] = -9
        for d, supply in p.items():
            pos["minimum", side][0] = -cycle_count
            pos["maximum", side][0] = 2 * cycle_count
            for t0, excess in product(
                combinations_with_replacement(sorted(q), d), range(cycle_count + 1)
            ):
                if any(t0.count(e) > q[e] for e in q):
                    continue
                if not ok(side, d, t0):
                    continue
                D, E = (cycle[side], cycle[rev]) if cycle else ((), ())
                if cycle and excess and (d not in D or any(E.count(e) > t0.count(e) for e in E)):
                    continue
                if cycle and not excess and D.count(d) == supply:
                    continue
                W = sum(p.values()) - 1 - sum(e - 1 for e in t0) + excess
                if W < 0 or 2 * excess > sum(e - 1 for e in t0) and max(p) < 4:
                    continue
                a = side, d, t0
                n = system.var()
                eq["total", side][n] = 1
                if cycle:
                    pp = pos["cycle", side, d, excess]
                    pp[n] = -23425
                    pp[0] = {1: 8433, 2: 19881}.get(d, 23425) * (
                        D.count(d) if excess else supply - D.count(d)
                    )

                F = fixed[rev]
                if F:
                    uniq, L = F
                    K = L.count(d) if uniq in t0 else supply - L.count(d)
                    pos["fcap", side, d, uniq in t0][0] = {1: 8433, 2: 19881}.get(d, 23425) * K
                    pos["fcap", side, d, uniq in t0][n] = -23425
                F = fixed[side]
                if F:
                    _, L = F
                    for e in q:
                        eq["fcol", n, e][n] = -L.count(e)

                pos["cap", side, d][n] = -23425
                pos["cap", side, d][0] = {1: 8433, 2: 19881}.get(d, 23425) * supply
                pos["single", a][n] = 1
                eq["unit", n][n] = -1
                eq["inc", n][n] = 1
                for e, m in q.items():
                    eq["incnum", n, e][n] = -t0.count(e)
                    eq["colcount", n, e][n] = -m
                    pos["neigh", side, e][0] = e * m
                    eq["paths", n, e][n] = -t0.count(e) * (e - 1)
                # Groups give degrees of the shared neighbors and own degree.
                g = {(None, d): 1}
                for f, m in p.items():
                    if m == (f == d):
                        continue
                    eq["count", n, f][n] = -m + int(f == d)
                    for s in range(min(min(f, d) - int(d == f), excess + 1) + 1):
                        for S in combinations(t0, s):
                            if 1 in S:
                                continue
                            if cycle and s == 2 and (tuple(sorted((d, f))) != D or S != E):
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
                    eq["degree", n, i][y] = -f
                # W rows are disjoint from the root. Charge repeated contacts
                # with W and paths through overfull groups to other cycles.
                eq["wall", n][n] = -W
                pos["local", n][n] = cycle_count
                pos["over", n][n] = cycle_count
                pos["inside", n][n] = 2 * cycle_count
                for i, (S, f) in enumerate(g):
                    if i:
                        t = len(S) * (len(S) - 1) // 2
                        if not S:
                            eq["wall", n][M[i]] = 1
                        pos["minimum", side][M[i]] = t
                        pos["maximum", side][M[i]] = -t
                        pos["local", n][M[i]] = -t
                        pos["over", n][M[i]] = -t
                        pos["inside", n][M[i]] = -2 * t
                        slack = system.var()
                        pos["inside", n][slack] = -1
                        pos["positive", slack][slack] = 1
                        pos["budget", n, i][slack] = 1
                        pos["budget", n, i][M[i]] = W + (f - 1) * int(not S)
                for e, nq in q.items():
                    for inc in range(2):
                        if inc > t0.count(e) or 1 - inc > nq - t0.count(e):
                            continue
                        allowed = [
                            i
                            for i, (S, f) in enumerate(g)
                            if i and ((e in S) if inc else (len(S) < f))
                        ]
                        for idx in combinations_with_replacement(allowed, e - inc):
                            c = (inc,) + tuple(idx.count(i) for i in range(1, len(g)))
                            if any(j > m for j, m in zip(c, g.values())):
                                continue
                            other = tuple(sorted(f for j, (S, f) in zip(c, g) for _ in range(j)))
                            if any(other.count(f) > m for f, m in p.items()):
                                continue
                            if any(
                                sum(j * S.count(r) for j, (S, f) in zip(c, g) if S)
                                > t0.count(r) * (r - 1)
                                for r in t0
                            ):
                                continue
                            if sum(j * max(0, len(S) - 1) for j, (S, f) in zip(c, g) if S) > excess:
                                continue
                            cw = sum(j for j, (S, f) in zip(c, g) if S == ())
                            if cw > W:
                                continue
                            over = (
                                0
                                if inc
                                else sum(
                                    max(
                                        0,
                                        sum(j * S.count(r) for j, (S, f) in zip(c, g) if S)
                                        - t0.count(r),
                                    )
                                    for r in q
                                )
                            )
                            if over > cycle_count - excess:
                                continue
                            if cycle and over and e not in E:
                                continue
                            if cycle and excess and E.count(e) == nq and not inc:
                                continue
                            if (
                                cycle
                                and inc
                                and D.count(d) == supply
                                and E.count(e) == nq
                                and not any(j and S and len(S) == 2 for j, (S, f) in zip(c, g))
                            ):
                                continue
                            # Record both internal degrees of each simple path.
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
                            if not ok(rev, e, other):
                                continue
                            b = rev, e, other
                            u, z, energy = system.var(), system.var(), system.var()
                            eq["colcount", n, e][u] = 1
                            F = fixed[side]
                            if F:
                                eq["fcol", n, e][u] = int(F[0] in other)
                            pos["over", n][u] = -over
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
                                        pos["budget", n, i][u] = -c[i] * cw
                                    eq["degree", n, i][u] = c[i]
                                    if i and inc:
                                        eq["share", n, i, e][u] = c[i]
                for i, (_, f) in enumerate(g):
                    energy = system.var()
                    pos["sum", side, f][energy] = -1
                    system.energy(M[i], 1, flux[i], energy)
    return system


def degree_pairs(profile):
    for d, f in combinations_with_replacement(profile, 2):
        if (d, f) != (2, 2) and (d != f or profile[d] >= 2):
            yield d, f


def refinements():
    """Exhaust the remaining small four-cycle counts for the four pairs."""
    for (i, j), limit in LIMIT.items():
        order = [P[i], P[j]]
        for r in range(limit):
            tag = f"r{i}{j}{r}"
            if i == 0 and j == 1 and r in (1, 2):
                for t in combinations_with_replacement(P[j], 2):
                    if any(t.count(e) > P[j][e] for e in t):
                        continue
                    if r == 1 and t in ((2, 2), (2, 3)):
                        continue
                    yield tag + str(t), cycles(order, r, fixed=((2, t), None))
                if r == 1:
                    for t in [(2, 2), (2, 3)]:
                        for D, E in product(*map(degree_pairs, order)):
                            yield (
                                tag + str((t, D, E)),
                                cycles(order, r, fixed=((2, t), None), cycle=(D, E)),
                            )
            elif i == j == 1 and r <= 1:
                yield tag + "high", cycles(order, r, high=True)
                if r == 1:
                    fixed = ((4, (3, 3, 3, 3)),) * 2
                    yield tag + "apart", cycles(order, r, equal=True, fixed=fixed)
                    fixed = ((4, (3, 3, 3, 4)),) * 2
                    for D, E in combinations_with_replacement(degree_pairs(P[i]), 2):
                        yield (
                            tag + str((D, E)),
                            cycles(order, r, equal=D == E, fixed=fixed, cycle=(D, E)),
                        )
            else:
                yield tag, cycles(order, r, equal=i == j)


def all_cases():
    for i, j in combinations_with_replacement(range(len(P)), 2):
        if (i, j) != (0, 0):
            yield f"base{i}{j}", base(i, j)
    yield from refinements()
    yield from tt_centers.cases()


def run(create=False):
    if not __debug__:
        raise RuntimeError("run without -O")
    data = {} if create else json.loads(gzip.decompress(FILE.read_bytes()))
    seen = set()
    largest = None
    for key, s in all_cases():
        if key in seen:
            raise ValueError("duplicate label")
        seen.add(key)
        if create:
            data[key] = certificate(s)
        bound = check(s, data[key])
        if largest is None or bound > largest:
            largest = bound
    print(len(seen), "reflected-flow certificates verified, largest residual bound", largest)
    rows = tuple(
        frozenset(map(int, r))
        for r in ["0123", "045", "068", "079", "14", "15", "267", "378", "289", "369"]
    )
    if create:
        sys.path.insert(0, str(FILE.parent.parent))
        from reflected_31 import propose

        data["last"] = propose(rows)
    verify(rows, data["last"])
    print("verified the final zero-rectangle dual")
    if set(data) != seen | {"last"}:
        raise ValueError("coverage")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
