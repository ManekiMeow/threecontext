"""Independent vectorized enumeration of all labelled block-count triples.

Compare the complete survivor set (not just its cardinality) with the 48
relabelings of the C++ canonical census. NumPy is used only for integer/Boolean
array operations; all probability comparisons are precomputed as fractions.
"""
import argparse
from fractions import Fraction as F
import itertools
import json
from pathlib import Path
import numpy as np


def bound(q, r):
    # Independent finite optimization of the degree-implied closed simplex.
    a, b = F(q-1, 9), F(r-1, 9)
    def h(x, y):
        z = 1-x-y
        return F(0) if min(x, y, z) <= 0 else x*y*z/(x*y+x*z+y*z)
    if a+b >= 1:
        return F(0)
    values = [h(a, b), h(a, max(b, (1-a)/2)), h(max(a, (1-b)/2), b)]
    if a <= F(1, 3) and b <= F(1, 3):
        values.append(F(1, 9))
    return max(values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    args = parser.parse_args()
    blocks = np.array([x for x in itertools.product(range(6), repeat=4)
                       if min(x[0]+x[1], x[2]+x[3], x[0]+x[2], x[1]+x[3]) >= 1
                       and max(x[0]+x[1], x[2]+x[3], x[0]+x[2], x[1]+x[3]) <= 6
                       and ((x[0] and x[3]) or (x[1] and x[2]))], dtype=np.int64)
    row = blocks[:, [0, 2]]+blocks[:, [1, 3]]
    col = blocks[:, [0, 1]]+blocks[:, [2, 3]]
    regular = np.where((row[:, 0] == row[:, 1]) & (col[:, 0] == col[:, 1]) &
                       (row[:, 0] == col[:, 0]), row[:, 0], 0)
    allowed = np.zeros((7,)*4, dtype=bool)
    for q, r, s, t in itertools.product(range(1, 7), repeat=4):
        x, y = bound(q, r), bound(s, t)
        allowed[q, r, s, t] = x > F(4, 45) and y > F(4, 45) and x+y > F(1, 5)
    def compatibility(left, right):
        return allowed[left[:, 0, None], right[None, :, 0], left[:, 1, None], right[None, :, 1]]
    rr, cr, cc = compatibility(row, row), compatibility(col, row), compatibility(col, col)
    regok = ((regular[:, None] == 0) | (regular[None, :] == 0) |
             ((regular[:, None] == 3) & np.isin(regular[None, :], [3, 4])) |
             ((regular[:, None] == 4) & (regular[None, :] == 3)))
    counts = dict(after_degree=0, after_regular=0, after_sumset=0, after_quotient_triangle=0)
    powers = 6**np.arange(11, -1, -1, dtype=np.int64)
    survivors = []
    for i, ab in enumerate(blocks):
        for j in np.flatnonzero(rr[i]):
            ac = blocks[j]
            keep = cr[i] & cc[j]
            counts['after_degree'] += int(keep.sum())
            keep &= regok[i, j] & regok[i] & regok[j]
            counts['after_regular'] += int(keep.sum())
            triangle = np.zeros(len(blocks), dtype=bool)
            for a, b, c in itertools.product(range(2), repeat=3):
                x, y, z = ab[2*a+b], ac[2*a+c], blocks[:, 2*b+c]
                present = (x > 0) & (y > 0) & (z > 0)
                triangle |= present
                keep &= ~present | (x+y+z <= 6)
            counts['after_sumset'] += int(keep.sum())
            keep &= triangle
            counts['after_quotient_triangle'] += int(keep.sum())
            prefix = np.array([ab[0], ab[1], ac[0], ac[1], ab[2], ab[3], ac[2], ac[3]]) @ powers[:8]
            survivors.append(prefix+blocks[keep] @ powers[8:])
    actual = np.sort(np.concatenate(survivors))
    assert len(actual) == len(np.unique(actual))
    keys = np.array([list(map(int, line)) for line in args.input.read_text().splitlines()], dtype=np.int64)
    pairs = [(a, b) for a in range(6) for b in range(a+1, 6) if a//2 != b//2]
    expanded = []
    for p in itertools.permutations(range(3)):
        for swaps in itertools.product(range(2), repeat=3):
            o = [2*p[k]+(i ^ swaps[k]) for k in range(3) for i in range(2)]
            indices = [pairs.index(tuple(sorted((o[a], o[b])))) for a, b in pairs]
            expanded.append(keys[:, indices] @ powers)
    expected = np.unique(np.concatenate(expanded))
    assert np.array_equal(actual, expected), 'The independent labelled census differs'
    print(json.dumps({'independent_labelled_set_equal': True, 'pair_blocks': len(blocks),
                      'classes': len(keys), **counts}, indent=2))


if __name__ == '__main__':
    main()
