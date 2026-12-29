"""Pair profiles of a graph, computed from the definition. Own code."""
from itertools import permutations
SIZES = (10, 10, 11)
CON = [list(range(0, 10)), list(range(10, 20)), list(range(20, 31))]


def orders():
    return [p for p in permutations(range(3))]


def size(o):
    return tuple(SIZES[k] for k in o)


def profile(nb, o, i, j):
    """(sizes, dest, edge, counts) for the physical order o, i in o[0], j in o[0] or o[1]."""
    dest = 0 if j in CON[o[0]] else 1
    counts = []
    cells = {}
    for k in range(3):
        row = [0, 0, 0]
        for z in CON[o[k]]:
            if z in (i, j):
                continue
            m = (nb[z] >> i & 1) + 2*(nb[z] >> j & 1)
            if m:
                row[m-1] += 1
                cells.setdefault((k, m), []).append(z)
        counts.append(tuple(row))
    return (size(o), dest, bool(nb[i] >> j & 1), tuple(counts)), cells


def pairs(nb):
    for o in orders():
        A, B = CON[o[0]], CON[o[1]]
        for i in A:
            for j in A + B:
                if j != i:
                    key, cells = profile(nb, o, i, j)
                    yield o, i, j, key, cells
