"""Pairwise incomparable lists opposite a six into the eleven. See SIX_INCOMPARABLE.md."""

import argparse
import gzip
import json
from pathlib import Path

import six_roles as roles
from seven_labels import add
from six_from_eleven import Cover, verify
from six_twins import remaining as before

FILE = Path(__file__).with_suffix(".json.gz")
PATTERN = (1, 3, 12)


def populations():
    table = dict(enumerate(roles.populations(PATTERN)))
    for i, (co, op) in table.items():
        if (
            co[7] <= 2
            and not roles.opposite_six(co)
            and max(
                sum(n for q, n in co.items() if q >> k & 1) + 5 - m.bit_count()
                for k, m in enumerate(PATTERN)
            )
            <= 8
        ):
            yield i, co, op


def cases():
    for i, co, op in populations():
        if i in (6, 8, 9, 11):
            yield f"family34_{i:02}", co, op, "base", ()
            continue
        for r in range(co[0] - 2):
            for j in (0, 1, 2):
                if r and not j:
                    continue
                tag = f"ystar4_{i:02}_{r}{j}"
                if (i, r, j) in ((2, 0, 0), (2, 0, 1), (3, 1, 1)):
                    for mode in ("p0", "p1"):
                        yield mode + tag, co, op, mode, (r, j)
                elif i in (10, 12) and r == j == 0:
                    for hits in range(3 - co[2], 3):
                        for k in (1, 2, 3):
                            yield f"yk{i}_{hits}{k}", co, op, "k", (hits, k)
                elif (i, r, j) == (13, 1, 1):
                    yield "y13_30", co, op, "extra", (3, 0, 0, 1)
                    yield "y13_20", co, op, "extra", (2, 0, None, None)
                    for hits in (1, 2):
                        for k in (1, 2, 3):
                            yield f"y13_{hits}1_{k}0", co, op, "extra", (hits, 1, k, 0)
                elif (i, r, j) in ((12, 0, 1), (13, 1, 2)):
                    yield "lift" + tag, co, op, "lift", (r, j)
                else:
                    yield tag, co, op, "basic", (r, j)


def key(tag, *args):
    return tag


def build(tag, co, op, mode, args):
    if mode == "base":
        return roles.model(PATTERN, co, op)
    if mode in ("p0", "p1"):
        return split(PATTERN, co, op, *args, mode)
    if mode == "k":
        return split_k(PATTERN, co, op, *args)
    if mode == "extra":
        return split13(PATTERN, co, op, *args)
    z = Cover(*base_sides(PATTERN, co, op, *args))
    z.build()
    masses(z, co)
    if mode == "lift":
        enhance(z, args[-1])
    return z


def remaining():
    for s, co, op in before():
        if s != PATTERN:
            yield s, co, op


def base_sides(s, co, op, r=0, j=0):
    # r members of E miss the common position in U
    n, c, f, g = roles.layout(s, co, op)
    T, A, B = c
    R, E, C = T[-1], A[-1], B[-2]
    assert n[E] == co[0] and all(f(y, C) for y in T[:3])
    cells = []
    sizes = []
    for i, ni in enumerate(n):
        if i == R and j:
            cells.extend([(i, 0), (i, 1)])
            sizes.extend([j, 7 - j])
        elif i == E and r:
            cells.extend([(i, 0), (i, 1)])
            sizes.extend([r, n[i] - r])
        else:
            cells.append((i, 1))
            sizes.append(ni)

    def rel(u, v):
        (a, p), (b, q) = sorted((cells[u], cells[v]))
        if a == R and b == C:
            return int(p == 0)
        if a == E and b == C:
            return int(p == 1)
        if a == R and b == E and p == 0:
            if q == 1:
                return 0
            if j == 1:
                return 1
        return f(a, b)

    cls = [[i for i, (l, r) in enumerate(cells) if l in g] for g in c]
    sym = [[cells.index((aut[i], r)) for i, r in cells] for aut in g if aut[C] == C]
    assert all(all(rel(i, j) == rel(a[i], a[j]) for i in a for j in a) for a in sym)
    return sizes, cls, rel, sym


def masses(z, co):
    T, A, _ = z.C
    n, d = (73, 500) if co[2] == 1 else (4, 25)
    z.pos.append(n * z.one - d * (z.p(T[0]) + z.p(T[1])))
    if co[7] == 2:
        z.pos.append(8 * z.one - 45 * (z.p(A[0]) + z.p(A[1])))
    z.dedup()


def enhance(z, j):
    T, A, B = z.C
    limits = {}
    for i in [*A[1:], *B]:
        n = sum(z.adj(i, k) == 1 for k in T[:3])
        if i == B[-2]:
            if j:
                limits[i] = (j, j)
            continue
        if i in B:
            limits[i] = (3 - n, 5 - n)
        else:
            launch = sum(z.adj(i, b) != 0 for b in B[:5])
            upper = min(6 - n, 3 if launch <= 1 else 4 if launch <= 2 else 6)
            limits[i] = (max(1, 3 - n), upper)
    add(z, T[3:], limits)


def split(s, co, op, r, j, mode):
    n, c, f, g = base_sides(s, co, op, r, j)
    T, A, B = c

    def role(a):
        return sum(1 << i for i in T[:3] if f(i, a) == 1)

    (w,) = [a for a in A if role(a) == 4]
    assert n[w] == 2
    split = [(1, 4), (1, 8)] if mode == "p0" else [(1, 12), (1, -1)]
    L = [
        (i, x, m) for i in range(len(n)) for x, m in (split if i == w else [(n[i], -1)])
    ]
    sizes = [x for _, x, m in L]
    cls = [[i for i, (l, r, m) in enumerate(L) if l in g] for g in c]

    def rel(u, v):
        (i, x, m), (t, y, h) = sorted((L[u], L[v]))
        if i == w and m >= 0 and t in B[:5]:
            return int(m >> (t - B[0]) & 1)
        return f(i, t)

    sym = []
    for p in g:
        q = []
        for i, k, m in L:
            if m >= 0:
                m = sum(1 << (p[b] - B[0]) for b in B[:5] if m >> (b - B[0]) & 1)
            if (p[i], k, m) not in L:
                break
            q.append(L.index((p[i], k, m)))
        else:
            assert all(rel(i, j) == rel(q[i], q[j]) for i in q for j in q)
            sym.append(q)
    z = Cover(sizes, cls, rel, sym)
    z.build()
    masses(z, co)
    return z


def split_k(s, co, op, t, k):
    n, c, f, g = base_sides(s, co, op, 0, 0)
    T, A, B = c
    R, E, C = T[-1], A[-1], B[1]
    D = next(a for a in A if [f(i, a) for i in T[:3]] == [0, 1, 0])
    assert n[E] == 3 and t in [1, 2] and t + n[D] >= 3 and 0 <= k <= 3
    L = [
        (i, r)
        for i in range(len(n))
        for r in ([0, 1] if i == E or (i == R and k) else [1])
    ]
    sizes = [
        ([k, n[i] - k][r] if i == R else [t, n[i] - t][r] if i == E else n[i])
        for i, r in L
    ]
    cls = [[i for i, (l, r) in enumerate(L) if l in g] for g in c]

    def rel(u, v):
        (i, x), (j, y) = sorted((L[u], L[v]))
        if i == E and j == C:
            return int(x == 0)
        if i == R and k:
            if j == C:
                return int(x == 0)
            if x == 0 and j == D:
                return 0
            if x == 0 and j == E:
                if y == 0:
                    return 0
                if k == 1 or t == 2:
                    return 1
        return f(i, j)

    sym = [[L.index((aut[i], r)) for i, r in L] for aut in g if aut[C] == C]
    assert all(all(rel(i, j) == rel(a[i], a[j]) for i in a for j in a) for a in sym)
    z = Cover(sizes, cls, rel, sym)
    z.build()
    masses(z, co)
    return z


def split13(s, co, op, t, a, k=None, b=None):
    n, c, f, g = base_sides(s, co, op, 1, 1)
    T, A, B = c
    J, R = T[-2:]
    M, E = A[-2:]
    C = B[1]
    D = next(a for a in A if [f(i, a) for i in T[:3]] == [0, 1, 0])
    assert n[E] == 3 and n[M] == n[J] == n[D] == 1 and t + a >= 2 and t + a <= 3
    L = [
        (i, r)
        for i in range(len(n))
        for r in ([0, 1] if (i == E and t < 3) or (i == R and k) else [0])
    ]
    sizes = [
        ([k, n[i] - k][r] if i == R and k else [t, n[i] - t][r] if i == E else n[i])
        for i, r in L
    ]
    cls = [[i for i, (l, r) in enumerate(L) if l in g] for g in c]

    def rel(u, v):
        (i, x), (j, y) = sorted((L[u], L[v]))
        if i == E and j == C:
            return int(x == 0)
        if i == M and j == C:
            return a
        if i == J:
            hit = 0 if a else 1 if t == 3 else b
            if j == C:
                return hit
            if j == D and hit is not None and not a:
                return 1 - hit
        if i == R and k is not None:
            if j == C:
                return int(k > 0 and x == 0)
            if k and x == 0:
                if j == D:
                    return 0
                if j == M and a:
                    return 0
                if j == M and b == 0 and k == 1:
                    return 1
                if j == E:
                    if y == 0:
                        return 0
                    if k == 1 or t == 2:
                        return 1
        return f(i, j)

    sym = [[L.index((aut[i], r)) for i, r in L] for aut in g if aut[C] == C]
    assert all(all(rel(i, j) == rel(a[i], a[j]) for i in a for j in a) for a in sym)
    z = Cover(sizes, cls, rel, sym)
    z.build()
    masses(z, co)
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for case in cases():
        name = key(*case)
        z = build(*case)
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 46 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
