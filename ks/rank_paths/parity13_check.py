"""Integer certificate for the seven-singleton-label path bound."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

TYPES = 'ISABCDXY'
J = dict(zip(TYPES, [0, 1, 3, 2, 1, 0, 2, 1]))
R = dict(zip(TYPES, [0, 0, 0, 1, 2, 3, 3, 4]))
CLIQUES = 'SAXY'
ONE = ('r',)


def moment(p, q):
    """Sum over cyclic words with opposite pairs p and q."""
    a, c, i = p
    b, d, j = q
    if J[a]+J[c]-i + J[b]+J[d]-j > 6:
        return None
    if any(x == y and x in CLIQUES for x in (a, c) for y in (b, d)):
        return None
    if 'I' in (a, b, c, d):
        if 'I' not in (a, c):
            a, c, i, b, d, j = b, d, j, a, c, i
        word = [t for t in (a, c, b, d) if t != 'I']
        if j:
            if b != d or j != J[b]:
                return None
            word.remove(b)
        elif b == d and b in CLIQUES:
            return None
        # The letter D aggregates all triples of R. It need not be a projection.
        if sum(R[t] for t in word) - 3*max(0, word.count('D')-1) > 7:
            return None
        return ('r', *sorted(word))
    p = min(a, c), max(a, c), i
    q = min(b, d), max(b, d), j
    return ('v', *sorted([p, q]))


def relations():
    eq, positive = [], []
    for a, c in combinations_with_replacement(TYPES, 2):
        for i in range(min(J[a], J[c])+1):
            p = a, c, i
            n = 6 - J[a] - J[c] + i
            if n < 0:
                continue
            levels = [t for t in TYPES if J[t] <= n and
                      (t not in CLIQUES or t not in (a, c))]
            ends = [t for t in (a, c) if t not in 'DI']
            if a == c and i == J[a]:
                ends = ends[:1]
            for b in levels:
                g = moment(p, ('I', b, 0))
                rhs = 4-len(ends), J[b], n, 7-sum(R[t] for t in ends)
                for k, target in enumerate(rhs):
                    row = Counter({g: -target})
                    for d in levels:
                        if d == 'I':
                            continue
                        for j in range(max(0, J[b]+J[d]-n), min(J[b], J[d])+1):
                            row[moment(p, (b, d, j))] += (1, j, J[d], R[d])[k]
                    eq.append(row)
            # Single middle letters and sums or differences of two.
            for k in (1, 2):
                for middle in combinations(levels, k):
                    for sign in ([1] if k == 1 else [1, -1]):
                        row = Counter()
                        for b in middle:
                            for d in middle:
                                for j in range(max(0, J[b]+J[d]-n), min(J[b], J[d])+1):
                                    row[moment(p, (b, d, j))] += 1 if b == d else sign
                        positive.append(row)
    for name, value in zip(['S', 'X', 'Y', 'XY', 'DX', 'AX', 'CX'], [4, 4, 4, 1, 2, 1, 1]):
        eq.append({('r', *name): 8, ONE: -value})
    return eq, positive


def main():
    eq, positive = relations()
    rows = eq + positive
    cert = json.loads(Path(__file__).with_name('parity13_dual.json').read_text())
    total = Counter()
    for name, weight in cert.items():
        i = int(name)
        assert 0 <= i < len(rows)
        assert type(weight) is int and (i < len(eq) or weight >= 0)
        for key, value in rows[i].items():
            if key is not None:
                total[key] += value * weight
    const = total.pop(ONE)
    error = sum(abs(v) for v in total.values())
    print(len(eq), 'equalities,', len(positive), 'inequalities')
    print('Constant', const, 'error coefficient sum', error)
    assert const + 256 * 20**4 * error < 0


if __name__ == '__main__':
    main()
