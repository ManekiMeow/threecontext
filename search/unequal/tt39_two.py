"""A 39-edge pair cannot have exactly two exceptional pairs per side."""

import gzip
import json
import sys
from collections import Counter
from itertools import combinations as C
from itertools import permutations
from itertools import product as P
from math import isqrt
from pathlib import Path

from column_dual import propose, verify
from final_defects import TWO, key, masks, relabel
from one_defect import det, tails
from tt39_one import columns, newton

I = range(10)


def ex_marked(t):
    # E sign coded -1 or +1, number on high rows, number of low partners h0
    for a in range(t, 3):
        b = a - t
        for E in [TWO, [((0, 1, -1),), ((0, 1, 1),)], [()]][a]:
            k = 1 + max((max(i, j) for i, j, z in E), default=-1)
            partners = [-1] * a + [1] * b
            for n in range(k, k + a + b + 1):
                for r in sorted(set(permutations(partners + [0] * (n - a - b)))):
                    if len(r) != n or any(r[i] == 0 for i in range(k, n)):
                        continue
                    if any(z == 1 and abs(r[i] - r[j]) > 1 for i, j, z in E):
                        continue
                    m = 3 - t
                    for chi in P((0, 1), repeat=n):
                        if sum(chi) > m or any(
                            z == -1 and chi[i] and chi[j] for i, j, z in E
                        ):
                            continue
                        if t and any(x == -1 and y for x, y in zip(r, chi)):
                            continue

                        def hit(p, E=E):
                            return (
                                tuple(sorted((*key(p[i], p[j]), z) for i, j, z in E))
                                == E
                            )

                        aut = [p for p in permutations(range(n)) if hit(p)]

                        def sig(p, r=r, chi=chi):
                            return tuple((r[i], chi[i]) for i in p)

                        base = sig(range(n))
                        if min(map(sig, aut)) < base:
                            continue
                        perms = [p for p in aut if sig(p) == base]
                        yield a, n, r, chi, E, perms


def marked(t, data):
    _a, k, r, chi, E, perms = data
    phi = {(i, j): (-1 if z < 0 else 2) for i, j, z in E}
    for i, j in C(range(k), 2):
        if (i, j) in phi:
            continue
        for z in range(k):
            e = next((v for a, b, v in E if key(i, z) == (a, b)), None)
            f = next((v for a, b, v in E if key(j, z) == (a, b)), None)
            if e and f:
                phi[i, j] = int(e == f)
    free = [e for e in C(range(k), 2) if e not in phi]
    for bits in P((0, 1), repeat=len(free)):
        H = {**phi, **dict(zip(free, bits))}

        def code(p, H=H):
            return tuple(H[key(p[i], p[j])] for i, j in C(range(k), 2))

        base = code(range(k))
        if min(map(code, perms)) < base:
            continue
        if any(chi[i] and chi[j] and H[i, j] < 0 for i, j in H):
            continue
        d = [
            3 - chi[i] - r[i] - sum(z for e, z in H.items() if i in e) for i in range(k)
        ]
        if min(d) < 0 or max(d) > 9 - k:
            continue
        n = 3 - t - sum(chi)
        if sum(d) > 3 * (9 - k) - n:
            continue
        # required hits in chi internal
        saved = sum(v for (i, j), v in H.items() if chi[i] and chi[j]) + t * sum(
            x * y for x, y in zip(r, chi)
        )
        if saved + t > 2:
            continue
        yield H, d, [p for p in perms if code(p) == base], saved + t


def words(d, h, k):
    # h free rows with chi=1
    n = 9 - k
    if not h:
        for A in masks(d, [x for x in range(1 << k) if x.bit_count() < 4], n):
            yield A
    else:
        from itertools import combinations_with_replacement

        for B in combinations_with_replacement(
            [x for x in range(1 << k) if x.bit_count() <= 2], h
        ):
            e = [d[i] - sum(m >> i & 1 for m in B) for i in range(k)]
            if min(e) < 0 or max(e) > n - h or sum(e) > 3 * (n - h):
                continue
            for A in masks(e, [x for x in range(1 << k) if x.bit_count() < 4], n - h):
                yield B + A


def candidates(t, a, count):
    for data in ex_marked(t):
        if data[0] != a:
            continue
        _, k, r, chi, _E, _ = data
        h = 3 - t - sum(chi)
        hit = sum(1 << i for i in range(k) if chi[i])
        for H, d, perms, saved in marked(t, data):
            for S in words(d, h, k):
                D = saved + sum((m & hit).bit_count() for m in S[:h])
                if D > 2 or D == 2 and a == 2:
                    continue

                def mark(p, S=S, h=h):
                    return tuple(
                        sorted(relabel(p, m) for m in S[:h])
                        + sorted(relabel(p, m) for m in S[h:])
                    )

                if any(mark(p) < S for p in perms):
                    continue
                count["records"] += 1
                rem = [0] * (k + 1) + [
                    3 - (j < h) - m.bit_count() for j, m in enumerate(S)
                ]
                init = [0] * (k + 1) + [2 * m + 1024 * (j < h) for j, m in enumerate(S)]
                for L in tails(rem, init, k + 1):
                    Dt = D + sum(
                        (L[j] >> i) & 1 for i, j in C(range(k + 1, k + h + 1), 2)
                    )
                    if Dt > 2 or Dt == 2 and a == 2:
                        continue
                    count["g"] += 1
                    q = (t,) + chi + (1,) * h + (0,) * (9 - k - h)
                    A = [[(3 if i == 0 else 4) * (i == j) for j in I] for i in I]
                    for i, j in C(I, 2):
                        z = (
                            (r[j - 1] if j <= k else 0)
                            if i == 0
                            else H[i - 1, j - 1]
                            if j <= k
                            else (L[j] >> i) & 1
                        )
                        A[i][j] = A[j][i] = 1 + z
                    assert [4 * A[i][i] - sum(A[i]) for i in I] == list(q)
                    if det(
                        [
                            [x - q[i] * q[j] for i, x in enumerate(row)]
                            for j, row in enumerate(A)
                        ]
                    ):
                        continue
                    count["rk"] += 1
                    g = det([row[:] for row in A])
                    if g < 0 or g != isqrt(g) ** 2:
                        continue
                    count["sq"] += 1
                    if not newton(A):
                        continue
                    count["survivors"] += 1
                    yield A, q, g


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    file = Path(__file__).with_suffix(".json.gz")
    data = [] if create else json.loads(gzip.decompress(file.read_bytes()))
    n = 0
    for t in (1, 0):
        for a in range(2, t - 1, -1):
            count = Counter()
            for A, chi, d in candidates(t, a, count):
                cols = columns(A, chi, d)
                rows = [{j for j, cj in enumerate(cols) if i in cj} for i in I]
                if create:
                    data.append(propose(rows, len(cols)))
                verify(rows, len(cols), data[n])
                n += 1
            print(t, a, count, flush=True)
    if n != len(data):
        raise ValueError("unused certificates")
    if create:
        file.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
