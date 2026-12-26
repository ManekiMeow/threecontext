"""Direct integer checks for the degree-two forests."""
import json
from collections import Counter
from pathlib import Path
from verify_two_hall import leading_minors


def forest(code):
    """Digits denote paths, S a three-edge star, L a single neighbour."""
    edges = []
    offset = 0
    for part in code:
        if part == 'L':
            component = [(0,)]
        elif part in ('S', 'T', 'Y'):
            component = [(0, 1), (0, 2), (0, 3)]
            if part == 'T':
                component.append((0, 4))
            if part == 'Y':
                component.append((3, 4))
        else:
            component = [(i, i+1) for i in range(int(part))]
        edges.extend(tuple(offset+j for j in e) for e in component)
        offset += 1 + max(map(max, component))
    return edges


def gram(edges):
    """Use event labels 0..m-1 for rows and m..n-1 for columns."""
    m = len(edges)
    n = m + max(j for edge in edges for j in edge) + 1
    labels = [(-1, -1)] + [(i, a) for i in range(n) for a in range(3)]

    def tag(v, w):
        i, a = v
        j, b = w
        if a > b:
            return tag(w, v)
        if a == -1:
            return 'state' if b == -1 else ('mass', j)
        l, r = sorted((i, j))
        across = l < m <= r
        hit = across and r-m in edges[l]
        if a == b == 0:
            if i == j:
                return ('mass', i)
            return ('edge', l, r) if hit else None
        if b == 1:
            return None if hit else ('P', l, r)
        if a == 1:
            return None if i == j else ('mixed', i, j)
        if a == 0 and across:
            return ('edge', l, r) if hit else None
        if l != r and r < m and set(edges[l]).isdisjoint(edges[r]):
            return None
        return ('T', l, r)

    return [[tag(x, y) for y in labels] for x in labels]


def target(m):
    # 8 [PR, Π_B R] − (9−m) |R|² for R the sum of all other rows.
    result = Counter({'state': m-1})
    for i in range(m):
        result['mass', i] = -7-m
        for j in range(m):
            if i != j:
                result['mixed', i, j] = 8
    return result


def check_identity(code, edges, m, data, rhs, closed=False):
    """First m rows are confined. Further rows may meet unlisted columns."""
    offset = len(edges)
    names = gram(edges)
    scale, weights, lower = data
    values = [scale, *weights] + [v for row in lower for v in row]
    if any(type(x) is not int for x in values) or scale <= 0 or len(weights) != m + closed:
        raise ValueError('bad multiplier')
    if list(map(len, lower)) != list(range(1, len(names)+1)):
        raise ValueError('bad matrix shape')
    matrix = [[lower[max(i, j)][min(i, j)] for j in range(len(names))]
              for i in range(len(names))]
    minors = list(leading_minors(matrix))
    terms = Counter()
    for i, row in enumerate(names):
        for j, name in enumerate(row):
            if name is not None:
                terms[name] += matrix[i][j]
    if closed:
        # The ten distinct neighbours exhaust the column context.
        terms['state'] += weights[-1]
        for j in range(offset, offset+10):
            terms['mass', j] -= weights[-1]
    for i, weight in enumerate(weights[:m]):
        terms['mass', i] += weight
        for j in edges[i]:
            terms['edge', i, offset+j] -= weight
    for key, v in rhs.items():
        terms[key] -= scale*v
    if any(terms.values()):
        raise ValueError({k: v for k, v in terms.items() if v})
    print(f'{code}: {len(minors)} positive leading minors, scale {scale}', flush=True)


def check(code, data):
    edges = forest(code)
    m = len(edges)
    check_identity(code, edges, m, data, target(m), closed=code == '11111')


CASES = ('4', 'T', 'Y', 'L2', 'L1111', '11111', '32', 'S2', 'S11',
         '3111', '222', '2211')

if __name__ == '__main__':
    data = json.loads(Path(__file__).with_name('forest.json').read_text())
    for code in CASES:
        check(code, data[code])
