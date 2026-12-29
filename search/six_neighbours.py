"""Small integer certificates for Theorem 3.93g. No solver required."""
import json
from pathlib import Path


def check_positive(matrix):
    """Exact Schur complements, scaled by a positive pivot."""
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            raise ValueError('nonpositive pivot')
        matrix = [[pivot*x - row[0]*y for x, y in zip(row[1:], matrix[0][1:])]
                  for row in matrix[1:]]


def check(m, h, bound, matrix):
    n = 5+m
    if len(matrix) != n or any(len(row) != n for row in matrix):
        raise ValueError('bad size')
    for i, row in enumerate(matrix):
        if any(type(x) is not int or x != matrix[j][i] for j, x in enumerate(row)):
            raise ValueError('expected symmetric integer matrix')
    left = list(range(1, m+1))
    right = list(range(m+1, n))
    tests = [left+right, [0]+left, [0]+right]
    tests.extend([0, i, i+m] for i in range(1, h+1))
    for indices in tests:
        check_positive([[matrix[i][j] for j in indices] for i in indices])
    for i in left:
        a, = {matrix[i][j] for j in right if i > h or j != i+m}
        if matrix[i][i] + 2*matrix[0][i] + 2*a > -10**6:
            raise ValueError('weak coefficient')
    value = 9*matrix[0][0] + sum(max(0, matrix[j][j]+2*matrix[0][j]) for j in right)
    if value >= bound*10**4:
        raise ValueError('bound failed')
    print(f'm={m}, h={h}, 9 p(D) <= {value}/1000000 < {bound}/100')


if __name__ == '__main__':
    matrices = json.loads(Path(__file__).with_suffix('.json').read_text())
    for case, matrix in zip([(3, 2, 206), (3, 3, 259), (4, 3, 266), (4, 4, 323)],
                            matrices, strict=True):
        check(*case, matrix)
