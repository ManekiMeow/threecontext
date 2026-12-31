"""Finite ingredients for the non-mixture example in dimension nine."""
from itertools import product
from fractions import Fraction


def reflection(u):
    r = range(len(u))
    d = sum(k*k for k in u)
    return [[int(i == j)-Fraction(2*u[i]*u[j], d) for j in r] for i in r]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def check():
    indices = range(3)
    U, V = [reflection(u) for u in [(1, 1, 1), (1, 2, 4)]]
    for W in (U, V):
        assert all(all(row) for row in W)
        assert all(dot(W[i], W[j]) == int(i == j)
                   for i, j in product(indices, repeat=2))
    assert all(dot(u, v) for u in U for v in V)
    # Entries are unoriented edge lengths in units of 2 pi / 5.
    M = [(1, 1, 2), (1, 2, 1), (2, 1, 2)]
    def orientations(row):
        return [s for s in product((1, -1), repeat=3) if dot(s, row) % 5 == 0]
    for line in M + list(zip(*M)):
        oriented = orientations(line)
        assert len(oriented) == 2
        # The three directions are pairwise nonparallel as *lines*.
        for s in oriented:
            assert all((2*t*x) % 5 for t, x in zip(s, line))
    for signs in product(*(orientations(row) for row in M)):
        assert any(dot(col, s) % 5 for col, s in zip(zip(*M), zip(*signs)))
    print('d=9, two orthogonal frames with no zero entries or cross overlaps.')
    print('Each line has 2 orientations, none of 8 row choices closes every column.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    check()
