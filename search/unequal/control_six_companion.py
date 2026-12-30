"""Test the exact pair subtraction in SIX_PROFILES.md on a formal signed flow."""

from collections import Counter
from itertools import permutations

import joint_triples_cover as cover
from control_triples_two import flows, tables


def fixture():
    T, A, B = frozenset(range(10)), frozenset(range(10, 21)), frozenset(range(21, 31))
    E = [set() for _ in range(31)]

    def link(x, targets):
        for y in targets:
            E[x].add(y)
            E[y].add(x)

    link(10, {0, 1, 2, 25, 26, 27, 28, 29, 30})
    link(11, {0, 1, 2, 3, 27, 28, 29, 30})
    for i in range(3):
        link(i, {21, 22, 23, 24} - {21 + i})
        for j in (12 + 2 * i, 13 + 2 * i):
            link(j, {i, 21 + i, 30})
        link(18 + i, {21 + i, 24, 25 + i})
    link(3, {25, 26, 12, 13, 20})
    link(4, {22, 27, 28, 12, 13, 18})
    link(5, {28, 29, 30, 18, 19, 20})
    link(6, {29, 30, 25, 19, 20})
    # 8,9 fit the required profile without using the six. 7 gives
    # the same union size in B but the wrong intersection size in A.
    link(7, {25, 26, 29, 12, 13, 14, 16})
    link(8, {25, 26, 27, 12, 13, 14, 15})
    link(9, {25, 26, 28, 12, 13, 16, 17})
    for S, R, U in permutations((T, A, B)):
        assert all(not E[i] & E[j] & U for i in S for j in R & E[i])
    return flows((T, A, B), E)


def check():
    contexts, E, G, den = fixture()
    T, A, B = contexts
    s, _, evaluate, step, unit, plain, projection, entries = tables(contexts, E, G, den)
    order = (10, 11, 10)
    (test,) = cover.rows(s, order, partner=True, triples=False, companion=True)
    key, block = test
    assert key == ((4, 3), 0)
    assert {x for x in A if len(E[x] & B) == 6} == {10}
    assert E[10] & T == {0, 1, 2}
    exact = set()
    for y, z in permutations(T, 2):
        H, K = E[y] & A, E[z] & A
        L, M = E[y] & B, E[z] & B
        if (
            len(H) == len(K) == 4
            and len(H & K) == 2
            and (len(L) == len(M) == 3 and len(L | M) == 4)
        ):
            exact.add((y, z))
    assert exact == set(permutations(range(3), 2)) | {(8, 9), (9, 8)}
    direct = Counter()
    residual = Counter()
    for y, z in [(8, 9), (9, 8)]:
        H, L = E[y] & A, E[y] & B
        U = L | (E[z] & B)
        cols = [
            plain(T),
            plain([y]),
            plain(H),
            plain(L),
            projection(y, B),
            plain(U),
            plain([z]),
        ]
        for i, j, ip in entries(cols):
            direct[i, j] += 10 * step * ip
        for i, group in enumerate(({y}, {z}, T - {y, z}, H, A - H, L, U - L, B - U)):
            residual[i] += 10 * unit // den * sum(den - 9 * G[v][v] for v in group)
    for i, row in enumerate(block):
        for j, f in enumerate(row):
            assert evaluate(f) == direct[i, j], (i, j)
    assert [evaluate(f) for f in cover.deficits(order, key, block)] == [
        residual[j] for j in range(8)
    ]
    print("Six assigned, two spare. All 49 entries and eight slacks agree.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
