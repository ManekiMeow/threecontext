"""Check the profile identities on nine synthetic signed flows.

The linear marginal, counting and reversal identities and the local
cones are tested. The contraction upper bounds are intentionally omitted.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from verify_subcubic import CASES, build

BASE = ('03', '012', '134', '235', '167', '289', '468', '479', '569', '578')
EDITS = (
    {2: '13', 3: '25', 4: '16', 5: '29'},
    {0: '0'},
    {0: '3'},
    {1: '02'},
    {1: '02', 6: '469', 7: '478'},
    {},
    {1: '014', 2: '123'},
    {6: '469', 7: '478'},
    {1: '014', 2: '123', 6: '469', 7: '478'},
)


def weights(side):
    # Distribute one unit of deficit. The fixtures have enough
    # cubic events to keep all weights positive.
    base = [F(2, 3) if len(v) == 1 else F(1, 10) if len(v) == 2 else 0
            for v in side]
    rest = (1-sum(base))/base.count(0)
    return [1-(u or rest) for u in base]


def transport(X, Y, p, q):
    """Signed row/column sums on a spanning tree of each relation."""
    out = {}
    for incident, scale in [(True, -1), (False, 2)]:
        deficit = [scale*x for x in p+q]
        tree = [0]
        parent = {}
        for v in tree:
            adj = [a+10 for a in X[v]] if v < 10 else Y[v-10]
            other = range(10, 20) if v < 10 else range(10)
            for u in other:
                if ((u in adj) == incident) and u not in tree:
                    parent[u] = v
                    tree.append(u)
        assert len(tree) == 20
        for u in tree[:0:-1]:
            v = parent[u]
            out[min(u, v), max(u, v)-10] = deficit[u]
            deficit[v] -= deficit[u]
        assert deficit[0] == 0
    return out


def audit(case, edits):
    adj = [{int(j) for j in edits.get(i, label)} for i, label in enumerate(BASE)]
    transpose = [{i for i in range(10) if j in adj[i]} for j in range(10)]
    sides = transpose, adj
    w = list(map(weights, sides))
    flux = transport(*sides, *w)
    s = build(*case)
    leaves, low, high, minimum, exact = case
    assert tuple(sum(len(v) == 1 for v in a) for a in sides) == leaves
    D = 30-sum(map(len, adj))
    R = sum(len(x & y) == 2 for x, y in combinations(adj, 2))
    assert low <= D <= high
    assert minimum is None or (R == minimum if exact else R >= minimum)
    data = Counter()
    data['one',] = 1
    if low != high:
        data['defect',] = D
    if minimum is not None and not exact:
        data['cycles',] = 2*R
    for side in (0, 1):
        a, b = sides[side], sides[1-side]
        same = leaves[0] == leaves[1]
        scale = F(1, 2 if same else 1)
        for i, star in enumerate(a):
            p = w[side][i]
            g = [flux.get((j, i) if side else (i, j), 0)/p for j in range(10)]
            t = tuple(sorted(len(b[j]) for j in star))
            labels = [(len(row), -1 if i == k else len(star & row))
                      for k, row in enumerate(a)]
            counts = Counter(labels)
            keys = [key for tag, *tail in s.ids if tag == 'root' for key in tail
                    if key[:2] == (0 if same else side, t)
                    and (minimum is None or counts == {(f, r): m for f, r, m in key[2]})]
            assert len(keys) == 1
            key, = keys
            cells = [[j for j, v in enumerate(labels) if v == (f, r)] for f, r, m in key[2]]
            assert sum(map(len, cells)) == 10
            data['root', key] += scale*p
            if low != high:
                data['root_D', key] += scale*p*D
            for j in range(10):
                c = tuple(len(b[j].intersection(cell)) for cell in cells)
                data['count', key, c] += scale*p
                data['flow', key, c] += scale*p*g[j]
                data['square', key, c] += scale*p*g[j]**2
            for k, cell in enumerate(cells):
                if k and minimum is None:
                    data['group', key, k] += scale*p*len(cell)
                data['group_energy', key, k] += scale*p*sum(
                    sum(g[j] for j in a[x])**2 for x in cell)
                if minimum is not None:
                    for l in range(1, k+1):
                        repeated = sum(x != y and len(a[x] & a[y]) == 2
                                       for x, y in product(cell, cells[l]))
                        if repeated:
                            data['twice', key, k, l] += scale*p*repeated
    assert not (set(data)-set(s.ids))
    vec = {i: data[key] for key, i in s.ids.items()}
    def dot(f):
        return sum(vec[i]*c for i, c in f.items())
    assert all(dot(f) == 0 for f in s.eq)
    energy = {i for key, i in s.ids.items() if key[0] in ('group_energy', 'square')}
    assert all(dot(f) >= 0 for f in s.pos if energy.isdisjoint(f))
    for block in s.blocks:
        x, y, z = map(dot, block)
        assert x >= 0 and x*x >= y*y+z*z
    print(case, len(s.eq), 'equations and', len(s.blocks), 'cones')


if __name__ == '__main__':
    for c, edits in zip(CASES, EDITS, strict=True):
        audit(c, edits)
