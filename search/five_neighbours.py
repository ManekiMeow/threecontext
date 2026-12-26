"""Small integer certificates for excluding a five-by-five tight zero rectangle."""
from itertools import combinations, permutations
import json
from pathlib import Path

from six_neighbours import check_positive


def patterns():
    """Five distinct missing sets of size at most two, up to permuting five letters."""
    letters = range(5)
    masks = [i for i in range(32) if i.bit_count() <= 2]
    actions = [{m: sum(1 << p[j] for j in letters if m >> j & 1) for m in masks}
               for p in permutations(letters)]
    seen = set()
    for rows in combinations(masks, 5):
        if rows in seen:
            continue
        seen.update(tuple(sorted(action[r] for r in rows)) for action in actions)
        yield rows


def blocks(pattern):
    d = list(range(1, 6))
    u = list(range(6, 11))
    yield d+u
    yield [0]+d
    yield [0]+u
    for mask in range(1, 32):
        rows = [i for i in d if pattern[i-1] & mask == mask]
        if rows:
            yield [0]+rows+[j for j in u if mask >> (j-6) & 1]


def allowed(mask):
    return [j for j in range(6, 11) if not mask >> (j-6) & 1]


def check(pattern, matrix):
    if len(matrix) != 11 or any(len(row) != 11 for row in matrix):
        raise ValueError('bad size')
    for i, row in enumerate(matrix):
        if any(type(x) is not int or x != matrix[j][i] for j, x in enumerate(row)):
            raise ValueError('expected symmetric integer matrix')
    for indices in blocks(pattern):
        check_positive([[matrix[i][j] for j in indices] for i in indices])
    for i, mask in enumerate(pattern, 1):
        a, = {matrix[i][j] for j in allowed(mask)}
        if matrix[i][i] + 2*matrix[0][i] + 2*a > -10**6:
            raise ValueError('weak coefficient')
    value = 9*matrix[0][0] + sum(max(0, matrix[j][j]+2*matrix[0][j]) for j in range(6, 11))
    if value >= 4*10**6:
        raise ValueError('bound failed')
    return value


if __name__ == '__main__':
    matrices = json.loads(Path(__file__).with_suffix('.json').read_text())
    values = [check(rows, matrix) for rows, matrix in zip(patterns(), matrices, strict=True)]
    print(f'{len(values)} patterns, 9 p(D) <= {max(values)}/1000000 < 4')
