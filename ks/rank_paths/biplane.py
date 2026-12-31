"""Exact finite check of the order-three biplane path table.

All nonempty fourth moments are multiplied by 25. The complete first
basis substitutes for I. Only Python and NumPy are required.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd

import numpy as np

P = 11
S = {1, 3, 4, 5, 9}
LEFT = set(range(P))
RIGHT = set(range(P, 2*P))
V = range(2*P)


def positive(x, y):
    return x == y or (x//P != y//P and abs(x-y) % P in S)


def fourth(x, y, z, w):
    if not (positive(x, y) and positive(y, z) and
            positive(z, w) and positive(w, x)):
        return 0
    count = len({x, y, z, w})
    if count == 1:
        return 25
    if count == 4:
        return -1
    return 1 if count == 3 or (x == z and w == y) else 5


def check_rectangles():
    # The affine group acts freely and transitively on rectangles.
    # Orient one and transport it, then count the signed boundary.
    rectangles = set()
    for i, k in combinations(LEFT, 2):
        neighbours = {j for j in RIGHT if positive(i, j) and positive(k, j)}
        assert len(neighbours) == 2
        rectangles.add((frozenset((i, k)), frozenset(j % P for j in neighbours)))
    counts = Counter()
    for t, s in product(LEFT, S):
        i, k, j, l = ( (t+s*v) % P for v in (0, 1, 4, 5) )
        rectangles.remove((frozenset((i, k)), frozenset((j, l))))
        counts[i, j] += 1
        counts[k, l] += 1
        counts[i, l] -= 1
        counts[k, j] -= 1
    assert not rectangles and len(counts) == 55 and not any(counts.values())


def maximal_remainders():
    for mask in range(1 << P):
        rows = {i for i in LEFT if mask >> i & 1}
        cols = {j for j in RIGHT if all(not positive(i, j) for i in rows)}
        if rows == {i for i in LEFT if all(not positive(i, j) for j in cols)}:
            assert len(rows | cols) < P or not (rows and cols)
            yield [int(i in LEFT)-int(i in rows | cols) for i in V]


def psd_rank(A):
    A = A.astype(object)
    rank = 0
    while A.any():
        diagonal = A.diagonal()
        assert diagonal.min() >= 0 and diagonal.max() > 0
        j = np.argmax(diagonal)
        A = diagonal[j]*A - np.outer(A[j], A[j])
        divisor = gcd(*A.flat)
        if divisor > 1:
            A = A // divisor
        rank += 1
    return rank


def check():
    check_rectangles()
    moments = np.array([fourth(*w) for w in product(V, repeat=4)]).reshape((2*P,)*4)
    assert np.array_equal(moments, moments.transpose(1, 2, 3, 0))
    assert np.array_equal(moments, moments.transpose(3, 2, 1, 0))
    # Sum down to degree three, where at least one pair repeats
    # in every nonzero word. Then check both full-basis identities.
    triples = np.array([fourth(x, x, y, z) for x, y, z in
                        product(V, repeat=3)]).reshape((2*P,)*3)
    pairs = np.array([[fourth(x, x, y, y) for y in V] for x in V])
    for side in (LEFT, RIGHT):
        for table, shorter in ((moments, triples), (triples, pairs),
                               (pairs, np.full(2*P, 25))):
            assert np.array_equal(table[list(side)].sum(axis=0), shorter)
    for x in V:
        assert np.array_equal(25*moments[x, :, x, :], np.outer(pairs[x], pairs[x]))
    endpoints = np.array(np.eye(2*P, dtype=int).tolist() + list(maximal_remainders()))
    assert len(endpoints) == 156
    for i, x in enumerate(endpoints):
        W = np.einsum('ijkl,i->jkl', moments, x)
        for j in range(i, len(endpoints)):
            matrix = np.einsum('jkl,k->jl', W, endpoints[j])
            assert np.array_equal(matrix, matrix.T)
            rank = psd_rank(matrix)
            if j < 2*P:
                assert rank <= 1
    print('55 rectangles with zero total signed boundary.')
    print('134 maximal cliques. All 12246 endpoint pairs PSD, vertex ranks at most one.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    check()
