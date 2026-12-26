"""Integer certificates for a six-cycle in a tight 3 by 3 Hall block."""
from collections import Counter
import json
from pathlib import Path

from verify_two_hall import leading_minors


# 0,1,2 are the confined rows E, 3,4,5 are V and 6 is an extra row z.
ROWS = (0, 1, 2, 6)
VECTORS = [(-1, -1)] + [(i, a) for i in range(7) for a in range(3)]


def entry(v, w, single):
    """Name one real Gram coefficient. -1 is the state, 0,1,2 are f,P,T."""
    i, a = v
    j, b = w
    if a > b:
        return entry(w, v, single)
    if a == -1:
        return 'state' if b == -1 else ('mass', j)
    if a == b == 0 and i == j:
        return 'mass', i
    across = (i in ROWS) != (j in ROWS)
    l, r = sorted((i, j))
    if across:
        if r == 6:
            # z meets only V0, or meets V0 and V1 with V2 unrestricted.
            missing = single and l != 3
            allowed = l == 3 or (not single and l == 4)
        else:
            missing = r == l + 3
            allowed = not missing
    if a == b == 0 or (a == 0 and b == 2 and across):
        return None if not across or missing else ('edge', l, r)
    if b == 1:  # [f, P] or [P, P]
        return None if across and allowed else ('P', l, r)
    if a == 1:  # [P, T]
        return None if i == j else ('mixed', i, j)
    # [T, T] or [f, T] for events in the same context
    return 'T', l, r


def check(single, data):
    scale, weights, lower = data
    values = [scale, *weights] + [v for row in lower for v in row]
    if any(type(x) is not int for x in values) or scale <= 0 or len(weights) != 3:
        raise ValueError('bad multiplier')
    if list(map(len, lower)) != list(range(1, 23)):
        raise ValueError('bad matrix shape')
    matrix = [[lower[max(i, j)][min(i, j)] for j in range(22)] for i in range(22)]
    minors = list(leading_minors(matrix))
    terms = Counter()
    for i, v in enumerate(VECTORS):
        for j, w in enumerate(VECTORS):
            name = entry(v, w, single)
            if name is not None:
                terms[name] += matrix[i][j]

    # Add the row-sum equalities.
    for i, weight in enumerate(weights):
        terms['mass', i] += weight
        for j in range(3, 6):
            if j != i+3:
                terms['edge', i, j] -= weight

    # Subtract scale * (8 [PR, Π_B R] - 5 |R|²), R = ψ - Σ_{i in ROWS} f_i.
    terms['state'] -= 3*scale
    for i in ROWS:
        terms['mass', i] += 11*scale
        for j in ROWS:
            if i != j:
                terms['mixed', i, j] -= 8*scale
    if any(terms.values()):
        raise ValueError({k: v for k, v in terms.items() if v})
    print(f'single={single}: {len(minors)} positive leading minors, det={minors[-1]}, '
          f'trace identity verified at scale {scale}')


if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('three_hall.json').read_text())
    for single, certificate in zip((True, False), data, strict=True):
        check(single, certificate)
