"""Formal tests for two simultaneous sixes using capacities one and two."""

from collections import Counter, defaultdict
from itertools import permutations

from control_triples_two import flows, tables
import joint_five_cover


def fixture(multiple):
    T, A, B = frozenset(range(10)), frozenset(range(10, 20)), frozenset(range(20, 31))
    E = [set() for _ in range(31)]

    def edge(x, y):
        E[x].add(y)
        E[y].add(x)

    for y in T:
        S = {y, y + 1, y + 2} if y != 3 else ({2, 3, 5} if multiple else {0, 2, 4})
        if y == 9:
            S = {9, 10, 0}
        for z in S:
            edge(y, 20 + z)
    for x in A:
        k = x - 10
        rows = {k, (k + 1) % 10, (k + 2) % 10}
        if k == 1:
            rows = {0, 1, 3}
        if k == 0 and not multiple:
            rows = {0, 1, 2, 3}
        U = set().union(*(E[y] & B for y in rows))
        targets = sorted(B - U)
        if k >= 2 or (k == 1 and not multiple):
            targets = targets[:5] if k % 2 else targets[-5:]
        for y in rows:
            edge(x, y)
        for z in targets:
            edge(x, z)
    for S, R, U in permutations((T, A, B)):
        assert all(not E[i] & E[j] & U for i in S for j in R & E[i])
    return flows((T, A, B), E)


def check(multiple):
    contexts, E, G, den = fixture(multiple)
    T, A, B = contexts
    mass = [G[i][i] for i in range(len(E))]
    s, values, evaluate, step, unit, plain, projection, entries = tables(
        contexts, E, G, den
    )
    raw = defaultdict(Counter)
    deficits = defaultdict(Counter)
    relevant = set()
    used = Counter()
    for y in T:
        Y = E[y] & B
        H = E[y] & A
        d = len(H), len(Y)
        for z in T - {y}:
            U = Y | (E[z] & B)
            I = H & E[z]
            centers = {x for x in I if len(E[x] & B) == 6}
            if centers:
                relevant.add(d)
            if not I or len(U) not in (4, 5):
                assert not centers
                continue
            capacity = 1 if len(U) == 5 else min(len(I), 2)
            residual = capacity - len(centers)
            used[len(centers)] += 1
            assert residual >= 0
            cols = [
                plain(T),
                plain([y]),
                plain(H),
                plain(Y),
                projection(y, B),
                plain([z]),
            ]
            for i, j, ip in entries(cols):
                raw[d][i, j] += 10 * step * residual * ip
            for i, L in enumerate(({y}, {z}, T - {y, z}, H, A - H, Y, B - Y)):
                deficits[d][i] += (
                    10 * unit // den * residual * sum(den - 9 * mass[v] for v in L)
                )
    assert used[0] and used[1] and bool(used[2]) == multiple
    n, m = len(s.blocks), len(s.pos)
    joint_five_cover.apply(s)
    assert len(s.blocks) == n + len(relevant) and len(s.pos) == m + 7 * len(relevant)
    for d, block in zip(sorted(relevant), s.blocks[n:], strict=True):
        for i, row in enumerate(block):
            for j, f in enumerate(row):
                assert evaluate(f) == raw[d][i, j], (d, i, j)
        for i in range(7):
            assert evaluate(s.pos[m]) == deficits[d][i] >= 0
            m += 1
    print(multiple, dict(used), len(relevant) * 43, "entries and slacks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(True)
    check(False)
