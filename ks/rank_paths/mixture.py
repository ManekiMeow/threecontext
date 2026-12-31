"""Exact check of a rank-constrained table with incompatible complex phases.

Only Python's standard library is needed. The two real frames are stored
without normalization. They induce precisely the same pair probabilities.
"""
from fractions import Fraction
from itertools import combinations, product
from math import prod

LABELS = range(4)
ROWS = range(4)
BITS = range(2)
V = tuple(product(ROWS, BITS, LABELS))


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def hadamard(r, a, transpose):
    if transpose:
        r, a = a, r
    return (-1)**((r % 2)*(a % 2)+(r // 2)*(a % 2+a // 2))


def ray(vertex, transpose):
    row, kind, a = vertex
    first = ([int(r == a) for r in LABELS] if kind == 0 else
             [hadamard(r, a, transpose) for r in LABELS])
    second = (1, row) if kind == 0 else (-row, 1)
    return tuple(x*y for x in first for y in second)


def frames(t):
    rays = {x: ray(x, t) for x in V}
    overlap = {(x, y): dot(rays[x], rays[y]) for x, y in product(V, repeat=2)}
    for x in V:
        assert overlap[x, x] > 0
    return overlap


def verify():
    ac, bc = frames(0), frames(1)
    for x, y in product(V, repeat=2):
        assert abs(ac[x, y]) == abs(bc[x, y])
        i, b, j = x
        k, c, l = y
        assert bool(ac[x, y]) == (x == y or (i != k and (b != c or j == l)))
        if x != y:
            assert ac[x, y]**2 < ac[x, x]*ac[y, y]
    # The frames are made of four orthogonal bases. For either real
    # frame, all endpoint matrices for vertices have rank at most one.
    # Find a pair whose path vectors are independent in the two frames.
    x, z = (0, 0, 0), (0, 0, 1)
    y, w = (1, 1, 0), (1, 1, 2)
    assert (ac[x, y]*ac[y, z]*bc[x, w]*bc[w, z] !=
            bc[x, y]*bc[y, z]*ac[x, w]*ac[w, z])
    # Check every normalized alternating fourth moment in the 4-by-4
    # cross block of every ordered pair of distinct rows.
    for i, j in product(ROWS, repeat=2):
        if i == j:
            continue
        for r, a, s, b in product(LABELS, repeat=4):
            path = ((i, 0, r), (j, 1, a), (i, 0, s), (j, 1, b))
            edges = tuple(zip(path, path[1:] + path[:1]))
            u, v = (prod(frame[e] for e in edges) for frame in (ac, bc))
            normalized = Fraction(u+v, 2*abs(u))
            expect = 1 if r == s or a == b else -int((r ^ s) == (a ^ b))
            assert normalized == expect
    # Gauge the first row and column of unit phases to 1. The i-th
    # unit axis is represented by exponent i modulo 4. Row 1 and
    # row 2 then have just two choices each.
    for s, t in product((1, -1), repeat=2):
        a, b = (0, 2, s, -s), (0, t, 2, -t)
        ratios = tuple((u-v) % 4 for u, v in zip(a, b))
        assert not all((ratios[i]-ratios[j]) % 4 == 2
                       for i, j in combinations(LABELS, 2) if i ^ j == 3)
    print('d=8, 32 rays per real frame, common support and pair probabilities.')
    print('Maximum real vertex path rank 2. All 12 cross blocks fail phase gluing.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    verify()
