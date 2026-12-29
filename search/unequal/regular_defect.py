"""Eighteen small determinant tests on the graph of repeated pairs."""

import json
from itertools import combinations
from math import isqrt
from pathlib import Path

from four_cycle import verify

FILE = Path(__file__).with_suffix(".json")
K4 = set(combinations(range(6, 10), 2))
P = {(6, 7), (7, 8), (8, 9)}
S = {(6, 7), (6, 8), (6, 9)}
T = {(6, 7), (6, 8), (7, 8)}
W = {(6, 7), (7, 8)}
M = {(6, 7), (8, 9)}
E = {(6, 7)}
A = set(combinations(range(3), 2))


def tests():
    # Triangle exits all distinct. Low vertices 3,4,5 and high vertices 6..9.
    base = A | {(0, 3), (1, 4), (2, 5)}
    for low, missing, words in [
        (set(), S, ("67", "68", "69")),
        (set(), T, ("67", "68", "78")),
        (set(), P, ("69", "78", "78")),
        (set(), P, ("67", "89", "78")),
        (set(), P, ("68", "79", "78")),
        ({(3, 4)}, W, ("7", "7", "68")),
        ({(3, 4)}, W, ("7", "8", "67")),
        ({(3, 4)}, M, ("8", "9", "67")),
        ({(3, 4)}, M, ("7", "9", "68")),
        ({(3, 4), (4, 5)}, E, ("6", "", "7")),
        ({(3, 4), (4, 5), (3, 5)}, set(), ("", "", "")),
    ]:
        yield (
            base
            | low
            | (K4 - missing)
            | {(i, int(j)) for i, w in enumerate(words, 3) for j in w}
        )
    # Two exits coincide. The diamond is 0..3, with tips 2,3.
    base = A | {(0, 3), (1, 3)}
    yield (
        base
        | {(2, 4), (3, 4), (4, 5)}
        | (set(combinations(range(5, 10), 2)) - {(5, 6), (5, 7), (8, 9)})
    )
    base = base | {(2, 4), (3, 5)}
    for low, missing, words in [
        (set(), W, ("67", "78")),
        (set(), M, ("67", "89")),
        (set(), M, ("68", "79")),
        ({(4, 5)}, E, ("6", "7")),
    ]:
        yield (
            base
            | low
            | (K4 - missing)
            | {(i, int(j)) for i, w in enumerate(words, 4) for j in w}
        )
    # All three coincide, leaving a cubic graph on six vertices.
    base = set(combinations(range(4), 2)) | set(combinations(range(4, 10), 2))
    yield base - ({(i, i + 1) for i in range(4, 9)} | {(4, 9)})
    yield base - (
        set(combinations(range(4, 7), 2)) | set(combinations(range(7, 10), 2))
    )


def matrix(edges, d=3, j=1):
    return [
        [d * (a == b) + j + int((min(a, b), max(a, b)) in edges) for b in range(10)]
        for a in range(10)
    ]


def det(a):
    if not a:
        return 1
    b = 1
    sign = 1
    while len(a) > 1:
        if not a[0][0]:
            k = next((i for i in range(1, len(a)) if a[i][0]), None)
            if k is None:
                return 0
            a[0], a[k] = a[k], a[0]
            sign = -sign
        p = a[0][0]
        out = []
        for row in a[1:]:
            r = []
            for x, y in zip(row[1:], a[0][1:]):
                q, t = divmod(p * x - y * row[0], b)
                assert not t
                r.append(q)
            out.append(r)
        b = p
        a = out
    return sign * a[0][0]


def minor(a, i, j):
    return [r[:j] + r[j + 1 :] for r in a[:i] + a[i + 1 :]]


def columns():
    assert __debug__
    small = []
    for i, edges in enumerate(tests()):
        assert len(edges) == 15 and all(a < b for a, b in edges)
        a = matrix(edges)
        assert all(sum(r) == 16 for r in a)
        d = det(a)
        if isqrt(d) ** 2 == d:
            small.append((i, d))
    assert i == 17 and small == [(1, 104**2), (4, 152**2), (17, 0)]
    # On a 104^2 square, inspect the nine smallest diagonal entries.
    inv = matrix(list(tests())[1], 5, 0)
    diag = sorted(det(minor(inv, i, i)) for i in range(10))
    assert 494 * (48 * sum(diag[:9]) + 9 * det(inv)) == 1113 * 48 * det(inv)

    # A possible incidence column of the remaining square 152^2.
    edges = list(tests())[4]
    a = matrix(edges)
    adj = [
        [(-1) ** (i + j) * det(minor(a, i, j)) for i in range(10)] for j in range(10)
    ]

    def dot(u, v):
        return sum(adj[i][j] for i in u for j in v)

    choices = {
        c
        for c in combinations(range(10), 4)
        if len(edges.intersection(combinations(c, 2))) == 3 and dot(c, c) == 152**2
    }
    assert len(choices) == 19
    frame = {
        tuple(map(int, c))
        for c in [
            "0126",
            "0138",
            "0235",
            "0479",
            "1249",
            "1457",
            "2578",
            "3468",
            "3679",
            "5689",
        ]
    }
    swap = (1, 0, 2, 4, 3, 5, 9, 8, 7, 6)
    other = {tuple(sorted(swap[i] for i in c)) for c in frame}
    assert {tuple(sorted((swap[i], swap[j]))) for i, j in edges} == edges
    assert frame | other == choices and len(frame & other) == 1
    for u, v in combinations(choices, 2):
        assert (dot(u, v) == 0) == ({u, v} <= frame or {u, v} <= other)
    return list(map(frozenset, sorted(frame)))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("use ordinary assertions")
    rows = columns()
    verify(rows, json.loads(FILE.read_text()))
    print("verified 18 determinant tests and one forced frame")
