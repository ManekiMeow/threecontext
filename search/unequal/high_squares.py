"""Partial-support duals at a high square in two nearly uniform tens."""

import gzip
import json
import sys
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

from flat_holes import D, marks
from local import verdict

from partial_dual import verify

FILE = Path(__file__).with_suffix(".json.gz")
I = range(4)
P = [p for p in permutations(I) if p[0] // 2 == p[1] // 2]
ACTION = {p: tuple(sum(((m >> z) & 1) << i for i, z in enumerate(p)) for m in range(16)) for p in P}


def exceptional():
    """A high vertex with four high neighbors and five or six incident squares."""
    for edges in [(3, 5, 6, 9, 10), (3, 5, 6, 9, 10, 12)]:
        c = [0] * 16
        c[15] = 1
        for e in edges:
            c[e] = 1
        for i in I:
            c[1 << i] = 3 - sum((e >> i) & 1 for e in edges)
        c[0] = 10 - sum(c)
        yield marks(c, True)


def transpose(rows):
    return tuple(sum(((m >> j) & 1) << i for i, m in enumerate(rows)) for j in I)


def images(w):
    for flip, v in enumerate([w, transpose(w)]):
        for p, q in product(P, repeat=2):
            yield tuple(ACTION[q][v[i]] for i in p), (flip, p, q)


def wings():
    # A two by two partial matching has one of seven forms.
    pairs = ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 2), (2, 1))
    seen = set()
    for a, b, c, d in product(pairs, repeat=4):
        w = tuple(x + 4 * y for x, y in zip(a + c, b + d))
        if w in seen or sum(map(int.bit_count, w)) > 6:
            continue
        orbit = list(images(w))
        seen.update(v for v, _ in orbit)
        label = min(v for v, _ in orbit)
        yield label, [s for v, s in images(label) if v == label]


@lru_cache(None)
def axis(u, v):
    # u,v count contacts with the other wing. Return four masks on a pair of wing columns.
    result = []
    for d, e in product((3, 4), repeat=2):
        if (d == 3 and u) or (e == 3 and v):
            continue
        x, y = d - 1 - u, e - 1 - v
        for both in range(1 + int(d == e == 4)):
            counts = 4 - x - y + both, x - both, y - both, both
            if min(counts) >= 0 and counts[0] <= 1:
                result.append(tuple(i for i, n in enumerate(counts) for _ in range(n)))
    return result


def meets(d, e, n):
    return 1 <= n <= 2 if d == e == 4 else n <= 1


@lru_cache(None)
def outside(w):
    # One side of the four outsider masks, ignoring their order.
    z = tuple(m.bit_count() for m in transpose(w))
    out = set()
    for a, b in product(axis(*z[:2]), axis(*z[2:])):
        for t in set(permutations(b)):
            if any({i, j} == {0, 3} for i, j in zip(a, t)):
                continue
            o = tuple(sorted(i + 4 * j for i, j in zip(a, t)))
            v = transpose(o)
            degrees = [1 + z[i] + v[i].bit_count() for i in I]
            if all(
                meets(degrees[i], degrees[j], sum((m >> i) & (m >> j) & 1 for m in w + o))
                for i, j in product((0, 1), (2, 3))
            ):
                out.add(o)
    return sorted(out)


def profiles(stats):
    for w, aut in wings():
        stats["wing shapes"] += 1
        for o, v in product(outside(w), outside(transpose(w))):

            def image(flip, p, q, o=o, v=v):
                x, y = (v, o) if flip else (o, v)
                return tuple(sorted(ACTION[q][i] for i in x)), tuple(
                    sorted(ACTION[p][i] for i in y)
                )

            if any(image(*g) < (o, v) for g in aut):
                continue
            stats["profiles"] += 1
            yield w, o, v


def lists(w, o, v):
    # First two anchor rows, then four wings, then four outsiders.
    fixed = [[15], [51]]
    for i, m in enumerate(transpose(v)):
        fixed.append([(1 << (i // 2)) | (w[i] << 2) | (m << 6)])
    return fixed + [
        [(r << 2) | (n << 6) for n in range(16) if r.bit_count() + n.bit_count() in (3, 4)]
        for r in o
    ]


def compatible(x, y):
    return meets(x.bit_count(), y.bit_count(), (x & y).bit_count())


def pair_allowed(A, B, i, j, x, y, budget):
    if not compatible(x, y):
        return False
    if any(
        not any((b >> i ^ x >> k) & 1 == (b >> j ^ y >> k) & 1 == 0 for b in t)
        for k, t in enumerate(B)
    ):
        return False
    common = x & y
    if common.bit_count() != 2:
        return True
    lower = 0
    for k, t in enumerate(A):
        if k in (i, j):
            continue
        costs = []
        for u in t:
            if common & u == common or not compatible(u, x) or not compatible(u, y):
                continue
            costs.append((x & u).bit_count() + (y & u).bit_count() - 2 if common & u else 0)
        if not costs:
            return False
        lower += min(costs)
    return lower <= budget


def possible(A, B, i, x, budget):
    if any(not any((b >> i ^ x >> j) & 1 == 0 for b in t) for j, t in enumerate(B)):
        return False
    misses = 0
    for j, t in enumerate(A):
        if j == i:
            continue
        ok = [y for y in t if pair_allowed(A, B, i, j, x, y, budget)]
        if not ok:
            return False
        misses += not any(x & y for y in ok)
    return x.bit_count() == 3 or misses <= 1


def reduce_lists(A, B, budget):
    # Work on copies so an optional later split cannot affect its siblings.
    A, B = list(A), list(B)
    changed = True
    while changed:
        changed = False
        for U, V in ((A, B), (B, A)):
            for i, t in enumerate(U):
                U[i] = [x for x in t if possible(U, V, i, x, budget)]
                if not U[i]:
                    return None
                changed |= len(U[i]) != len(t)
            if not any(not x & y for a, b in combinations(U, 2) for x in a for y in b):
                return None  # every pair on this side would meet
    return A, B


def raw(stats):
    for w, o, v in profiles(stats):
        e = sum(map(int.bit_count, w))
        result = reduce_lists(lists(w, o, v), lists(transpose(w), v, o), e)
        if result is not None:
            stats[e] += 1
            yield w, o, v, result


def bounds(A):
    return tuple(
        [{i for i in range(10) if test((m >> i) & 1 for m in choices)} for choices in A]
        for test in (all, any)
    )


def subproblems(A, B, e, depth, stats):
    stats["tested", depth] += 1
    if (yield bounds(A)):
        stats["dual", depth] += 1
        return
    if depth >= 3:
        raise ValueError("unexcluded partial profile", A, B)
    i = next((i for i, t in enumerate(A) if len(t) > 1), None)
    if i is None:
        raise ValueError("unexcluded single profile", A, B)
    for x in A[i]:
        if not e and not depth:
            assert i == 6 and {t >> 6 for t in A[i]} == {1, 2, 4, 8, 6, 9}
            if x >> 6 not in (1, 9):
                continue
        row = A.copy()
        row[i] = [x]
        result = reduce_lists(row, B, e)
        if result is not None:
            yield from subproblems(*result, e, depth + 1, stats)


def proofs(stats):
    for w, o, v, (A, B) in raw(stats):
        e = sum(map(int.bit_count, w))
        if not e:
            assert o == v == (5, 6, 9, 10)
        yield from subproblems(A, B, e, 0, stats)


def run(create=False):
    if not __debug__ or D != 50000:
        raise ValueError("expected ordinary assertions and the same interval")
    if create:
        from generate import round_dual, solve

        from partial_dual import propose

        local, duals = [], []
    else:
        local, duals = json.loads(gzip.decompress(FILE.read_bytes()))
    for i, s in enumerate(exceptional()):
        if create:
            ans = solve(
                s, options={"direct_solve_method": "faer", "static_regularization_constant": 1e-6}
            )
            local.append(round_dual(s, ans))
        if not verdict(s, local[i]):
            raise ValueError("local certificate", i)
    assert len(local) == 2
    stats = Counter()
    todo = proofs(stats)
    ok = None
    j = 0
    while True:
        try:
            required, possible_rows = todo.send(ok)
        except StopIteration:
            break
        if create:
            d = propose(required, possible_rows)
            try:
                verify(required, possible_rows, d, D)
            except ValueError:
                d = None
            duals.append(d)
            if not d:
                print("split", j, flush=True)
        witness = duals[j]
        ok = witness is not None
        if ok:
            verify(required, possible_rows, witness, D)
        j += 1
    assert len(duals) == j
    print(dict(stats))
    if create:
        FILE.write_bytes(
            gzip.compress(json.dumps([local, duals], separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
