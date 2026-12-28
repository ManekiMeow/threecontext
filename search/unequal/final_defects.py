"""One-sided codegree profiles for two and three exceptional pairs."""

import gzip
import json
import sys
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path

from one_defect import plus, tails
from regular_defect import det
from regular_moment import attempt, candidates, check, problem

FILE = Path(__file__).with_suffix(".json.gz")
TWO = (
    ((0, 1, -1), (0, 2, -1)),
    ((0, 1, -1), (0, 2, 1)),
    ((0, 1, -1), (2, 3, -1)),
    ((0, 1, -1), (2, 3, 1)),
    ((0, 1, 1), (2, 3, 1)),
)
I = range(10)


def key(i, j):
    return min(i, j), max(i, j)


def relabel(p, m):
    return sum(((m >> j) & 1) << i for i, j in enumerate(p))


def masks(needed, allowed, r):
    if r == 0:
        if not any(needed):
            yield ()
        return
    for j, m in enumerate(allowed):
        left = [x - ((m >> i) & 1) for i, x in enumerate(needed)]
        if min(left) < 0 or max(left) >= r or sum(left) > 3 * (r - 1):
            continue
        for C in masks(left, allowed[j:], r - 1):
            yield (m,) + C


def assignments(E, k, perms, allowed):
    pairs = list(combinations(range(k), 2))
    fixed = {(i, j): (-1 if z < 0 else 2) for i, j, z in E}
    for i, j in pairs:
        if (i, j) in fixed:
            continue
        for t in range(k):
            a = next((x for u, v, x in E if key(i, t) == (u, v)), None)
            b = next((x for u, v, x in E if key(j, t) == (u, v)), None)
            if a and b:
                fixed[i, j] = int(a == b)
    rest = [e for e in pairs if e not in fixed]
    for bits in product(range(2), repeat=len(rest)):
        marked = {**fixed, **dict(zip(rest, bits))}
        needed = [3 - sum(z for e, z in marked.items() if i in e) for i in range(k)]
        if min(needed) < 0 or max(needed) > 10 - k or sum(needed) > 3 * (10 - k):
            continue

        def links(p, marked=marked):
            return tuple(marked[key(p[i], p[j])] for i, j in pairs)

        base = links(range(k))
        if min(map(links, perms)) < base:
            continue
        stabilizer = [p for p in perms if links(p) == base]
        for C in masks(needed, allowed, 10 - k):
            if any(tuple(sorted(relabel(p, m) for m in C)) < C for p in stabilizer):
                continue
            yield marked, C


def complete(k, marked, C):
    left = [0] * k + [3 - m.bit_count() for m in C]
    for L in tails(left, [0] * k + list(C), k):
        G = [[0] * 10 for i in I]
        for i, j in combinations(I, 2):
            G[i][j] = G[j][i] = marked[i, j] if j < k else (L[j] >> i) & 1
        assert all(sum(row) == 3 for row in G)
        yield G


def mul(A, B):
    C = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in C] for row in A]


def newton(G, rooted):
    if det(plus([[4 * x for x in row] for row in G], 13, 0)) < 0:
        return
    N = [[6 * (i == j) + 2 * G[i][j] - 1 for j in I] for i in I]
    A = B = [[int(i == j) for j in I] for i in I]
    for _ in range(4):
        U, V, W = mul(A, A), mul(N, mul(B, B)), mul(A, B)
        A = [[2 * x + y for x, y in zip(a, b)] for a, b in zip(U, V)]
        B = [[4 * x for x in row] for row in W]
    z = det([row[:] for row in B])
    if z <= 0:
        return
    nums = [det(B[:i] + [A[i]] + B[i + 1 :]) for i in I]
    omit = nums[0] if rooted else min(nums)
    if 2 * (sum(nums) - omit) >= 27 * z:
        raise ValueError("inconclusive square-root bound", G)


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        certs = []
    else:
        certs = json.loads(gzip.decompress(FILE.read_bytes()))
    it = iter(certs)

    def excluded(s):
        if create:
            cert = attempt(s)
            certs.append(cert)
        else:
            cert = next(it)
        if cert is None:
            return False
        if not check(s, cert):
            raise ValueError("invalid integer separator")
        return True

    for star, family in [(None, TWO)] + [(d, candidates(3, d)) for d in range(4)]:
        rooted = star is not None
        n = survived = profiles = patterns = squares = 0
        for E in family:
            n += 1
            if rooted and excluded(problem(3, E)):
                continue
            survived += 1
            k = 1 + max(max(i, j) for i, j, z in E)
            perms = []
            for p in permutations(range(k)):
                if rooted and p[0] != 0:
                    continue
                if tuple(sorted((*key(p[i], p[j]), z) for i, j, z in E)) == E:
                    perms.append(p)
            allowed = []
            for m in range(1 << k):
                if m.bit_count() > 3 or min(relabel(p, m) for p in perms) < m:
                    continue
                if rooted and excluded(
                    problem(
                        3, E, k + 1, {(i, k): 1 if m >> i & 1 else -1 for i in range(k)}
                    )
                ):
                    continue
                allowed.extend(relabel(p, m) for p in perms)
            for marked, C in assignments(E, k, perms, sorted(set(allowed))):
                profiles += 1
                for G in complete(k, marked, C):
                    patterns += 1
                    h = det(plus(G))
                    if h >= 0 and h == isqrt(h) ** 2:
                        squares += 1
                        newton(G, rooted)
        print(star, n, survived, profiles, patterns, squares, flush=True)
    if create:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )
    elif next(it, False) is not False:
        raise ValueError("surplus certificates")
    print(sum(c is not None for c in certs), "integer exclusions")


if __name__ == "__main__":
    run("--generate" in sys.argv)
