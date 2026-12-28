"""One exceptional codegree cannot occur in a four-regular pair."""

import json
from itertools import combinations
from math import isqrt
from pathlib import Path

from four_cycle import verify

from regular_defect import det, minor

FILE = Path(__file__).with_suffix(".json")


def tails(left, past, i=2):
    if i == 10:
        yield past
        return
    for nxt in combinations((j for j in range(i + 1, 10) if left[j]), left[i]):
        if any(
            k not in nxt and past[k] == past[j] for j in nxt for k in range(i + 1, j)
        ):
            continue
        rem = list(left)
        edges = list(past)
        for j in nxt:
            rem[j] -= 1
            edges[j] += 1 << i
        yield from tails(rem, edges, i + 1)


def signed(s, r):
    n = 3 - s - r
    p = [0, 1] + [3] * r + [1] * n + [2] * n + [0] * (8 - r - 2 * n)
    d = [0, 0] + [3 - k.bit_count() for k in p[2:]]
    for masks in tails(d, p):
        g = [
            [int(bool(masks[max(i, j)] & (1 << min(i, j)))) for j in range(10)]
            for i in range(10)
        ]
        g[0][1] = g[1][0] = s
        yield g


def plus(g, d=3, j=1):
    return [
        [x + j + d * (r == c) for c, x in enumerate(row)] for r, row in enumerate(g)
    ]


def score(g):
    d = det(plus(g))
    if d < 0 or d != isqrt(d) ** 2:
        return None
    b = plus(g, 5, 0)
    diag = sorted(det(minor(b, i, i)) for i in range(10))
    if 48 * sum(diag[:9]) > 99 * det(b):
        return None
    return d


def eid(g):
    return " ".join(
        str(i) + str(j) for i, j in combinations(range(10), 2) if g[i][j] == 1
    )


def representatives():
    labels = iter(
        [
            "0123456789",
            "0123456789",
            "0123456789",
            "0123548679",
            "1026783459",
            "1026873459",
            "1028673459",
            "1028673549",
            "1027683549",
            "1027863549",
            "0123456789",
            "1032465897",
        ]
    )
    reps = {}
    counts = []
    for s in (-1, 2):
        for r in range(4 if s == -1 else 2):
            hits = 0
            for i, g in enumerate(signed(s, r), 1):
                assert all(g[j][j] == 0 and sum(g[j]) == 3 for j in range(10))
                d = score(g)
                if d is None:
                    continue
                hits += 1
                h = reps.setdefault((s, d), g)
                P = tuple(map(int, next(labels)))
                assert sorted(P) == list(range(10))
                assert all(
                    h[P[u]][P[v]] == g[u][v] for u, v in combinations(range(10), 2)
                )
            counts.append((i, hits))
    assert next(labels, None) is None
    assert counts == [(76, 1), (212, 9), (238, 0), (97, 0), (30, 2), (4, 0)]
    assert list(reps) == [(-1, 144**2), (-1, 104**2), (-1, 112**2), (2, 112**2)]
    return reps


def support(g):
    a = plus(g)
    d = det(a)
    adj = [
        [(-1) ** (i + j) * det(minor(a, i, j)) for i in range(10)] for j in range(10)
    ]

    def dot(u, v):
        return sum(adj[i][j] for i in u for j in v)

    def weight(c):
        return sum(g[i][j] for i, j in combinations(c, 2))

    t = sorted(
        c for c in combinations(range(10), 4) if weight(c) in (3, 4) and dot(c, c) == d
    )
    if d == 144**2:
        assert eid(g) == "02 03 04 05 16 17 18 19 23 24 35 45 67 68 79 89"
        assert [c for c in t if weight(c) == 4] == [(2, 3, 4, 5), (6, 7, 8, 9)]
        cols = [(2, 3, 4, 5), (6, 7, 8, 9)]
        cols.extend((0, i + 2, (i + 1) % 4 + 2, 6 + i) for i in range(4))
        cols.extend((1, 2 + i, (i + 1) % 4 + 6, (i + 2) % 4 + 6) for i in range(4))
        return list(map(frozenset, cols))
    if d == 104**2:
        assert len(t) == 10
        return list(map(frozenset, t))
    assert d == 112**2 and len(t) == 14
    w = 6 if g[0][1] == -1 else 8
    swap = list(range(10))
    swap[w], swap[w + 1] = w + 1, w
    assert all(g[i][j] == g[swap[i]][swap[j]] for i, j in combinations(range(10), 2))
    frame = {t[0]} | {c for c in t if dot(c, t[0]) == 0}
    other = {tuple(sorted(swap[i] for i in c)) for c in frame}
    assert len(frame) == 10 and set(t) == frame | other
    for u, v in combinations(t, 2):
        assert (dot(u, v) == 0) == ({u, v} <= frame or {u, v} <= other)
    return list(map(frozenset, sorted(frame)))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use ordinary assertions")
    for g, d in zip(
        representatives().values(), json.loads(FILE.read_text()), strict=True
    ):
        verify(support(g), d)
    print("verified 657 ordinary-graph tests and four forced frames")
