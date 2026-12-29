"""Direct integer verification of the nine noncubic subcubic exclusions.

The only imports are from the standard library. Run with Python 3.10+.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
import gzip
import json


# Numbers of leaves, lower and upper bounds on D, then a lower and
# exact (if stated) value of the number R of four-cycles.
CASES = (
    ((0, 0), 3, 10, None, False),
    ((0, 1), 2, 7, None, False),
    ((1, 1), 2, 7, None, False),
    ((0, 0), 2, 2, 0, True),
    ((0, 0), 2, 2, 1, False),
    ((0, 0), 1, 1, 0, True),
    ((0, 0), 1, 1, 1, True),
    ((0, 0), 1, 1, 2, True),
    ((0, 0), 1, 1, 3, False),
)


class Form(dict):
    def __add__(self, other):
        out = Form(self)
        for i, x in other.items():
            out[i] = out.get(i, 0) + x
        return out

    def __sub__(self, other):
        return self + (-1)*other

    def __rmul__(self, m):
        return Form((i, m*x) for i, x in self.items())


def total(forms):
    out = Form()
    for f in forms:
        for i, x in f.items():
            out[i] = out.get(i, 0) + x
    return out


class System:
    def __init__(self):
        self.ids = {}
        self.one = self.var('one')
        self.eq, self.pos, self.blocks = [], [], []

    def var(self, *key):
        assert key not in self.ids
        self.ids[key] = len(self.ids)
        return Form({self.ids[key]: 1})

    def psd(self, x, z, y):
        # The matrix (x,z;z,y) is PSD iff the following vector is Lorentz.
        self.blocks.append((x+y, x-y, 2*z))


def sizes(leaves, count, defect):
    return {1: leaves*count, 2: defect-2*leaves*count, 3: (10+leaves)*count-defect}


def profiles(p, q, minimum, exact):
    """Groups contain (degree, intersection with root, size or upper bound)."""
    for d in p:
        for t in combinations_with_replacement(q, d):
            if any(t.count(e) > q[e] for e in q):
                continue
            hits = sum(e-1 for e in t)
            base = [(d, -1, 1)]
            allowed = {f: range(min(f, d)+1-int(f == d)) for f in p}
            if minimum is None:
                for f in p:
                    for j in allowed[f]:
                        m = p[f]-int(f == d)
                        if j:
                            m = min(m, hits//j)
                        if m:
                            base.append((f, j, m))
                yield t, tuple(base)
                continue
            # Close to cubic, retain the exact group sizes.
            options = [combinations_with_replacement(allowed[f], p[f]-int(f == d)) for f in p]
            for labels in product(*options):
                if sum(map(sum, labels)) != hits:
                    continue
                r = sum(a.count(2) for a in labels)
                if r > d*(d-1)//2 or (exact and r > minimum):
                    continue
                groups = base + [(f, j, a.count(j)) for f, a in zip(p, labels)
                                 for j in sorted(set(a))]
                yield t, tuple(groups)


def shapes(groups, t, p, q):
    """Every opposite column uses e <= 3 group indices."""
    for e in q:
        for idx in combinations_with_replacement(range(len(groups)), e):
            c = tuple(idx.count(i) for i in range(len(groups)))
            if any(k > m or (k and ((c[0] and j == 0) or (not c[0] and j == f)))
                   for (f, j, m), k in zip(groups, c)):
                continue
            v = tuple(sorted(groups[i][0] for i in idx))
            if (c[0] and e not in t) or any(v.count(f) > p[f] for f in p):
                continue
            paths = sum(k*(j-c[0]) for (_, j, _), k in zip(groups[1:], c[1:]))
            yield c, v, paths


def repetitions(s, key, groups, rows, n):
    """Total weighted count of ordered repeated pairs, including the root."""
    d = groups[0][0]
    r = sum(m for _, j, m in groups if j == 2)
    result = 2*r*n
    for i, (f, a, m) in enumerate(groups):
        for j in range(1, i+1):
            g, b, k = groups[j]
            n_total = m*(k-int(i == j))*n
            shared = total(c[i]*(c[j]-int(i == j))*u for c, u, z in rows)
            twice = Form() if f == g == 2 else s.var('twice', key, i, j)
            none = n_total-shared+twice
            s.pos.extend([none, shared-2*twice, twice])
            if a+b > d:
                s.eq.append(none)
            result += (2-int(i == j))*twice
    return result, r*n


def build(leaves, low, high, minimum, exact):
    s = System()
    D = s.var('defect') if low != high else low*s.one
    same = leaves[0] == leaves[1]
    ranges = []
    for l in leaves:
        a, b = sizes(l, 1, low), sizes(l, 1, high)
        ranges.append({d: max(a[d], b[d]) for d in a if max(a[d], b[d])})
    if minimum is not None:
        twice_cycles = (2*minimum*s.one if exact else s.var('cycles'))
        s.pos.append(twice_cycles-2*minimum*s.one)
        root_cycles = Form()
        all_cycles = Form()
    balance = defaultdict(Form)
    single = defaultdict(Form)
    sets = defaultdict(Form)
    for side in range(1 if same else 2):
        other = 0 if same else 1-side
        p, q = ranges[side], ranges[other]
        masses, touches = defaultdict(Form), defaultdict(Form)
        weights, defects = [], []
        for t, groups in profiles(p, q, minimum, exact):
            key = side, t, groups
            d = len(t)
            n = s.var('root', key)
            v = s.var('root_D', key) if low != high else low*n
            weights.append(n)
            defects.append(v)
            s.pos.extend([v-low*n, high*n-v])
            masses[d] += n
            single[side, t] += n
            for e in q:
                touches[e] += t.count(e)*n
                sets[other, e] += t.count(e)*n
            rows = []
            for c, label, paths in shapes(groups, t, p, q):
                u, z, a = (s.var(tag, key, c) for tag in ('count', 'flow', 'square'))
                rows.append((c, u, z))
                s.psd(u, z, a)
                single[other, label] -= a
                A, B = (side, t), (other, label)
                if A != B:
                    balance[min(A, B), max(A, B), c[0], paths] += (1 if A < B else -1)*z
            s.eq.append(total(z for c, u, z in rows)-n)
            s.eq.append(total(c[0]*z for c, u, z in rows)+n)
            opp = sizes(leaves[other], n, v)
            for e in q:
                s.eq.append(total(u for c, u, z in rows if sum(c) == e)-opp[e])
                s.eq.append(total(c[0]*u for c, u, z in rows if sum(c) == e)-t.count(e)*n)
            own = sizes(leaves[side], n, v)
            for i, (f, j, m) in enumerate(groups):
                M = m*n if not i or minimum is not None else s.var('group', key, i)
                own[f] -= M
                s.eq.append(total(c[i]*u for c, u, z in rows)-f*M)
                if i:
                    s.eq.append(total(c[i]*c[0]*u for c, u, z in rows)-j*M)
                E = s.var('group_energy', key, i)
                s.psd(M, total(c[i]*z for c, u, z in rows), E)
                sets[side, f] -= E
            s.eq.extend(own[f] for f in p)
            if minimum is not None:
                pairs, repeats = repetitions(s, key, groups, rows, n)
                all_cycles += pairs
                root_cycles += repeats
                if exact:
                    s.eq.append(pairs-2*minimum*n)
        s.eq.extend([total(weights)-9*s.one, total(defects)-9*D])
        for f, count in sizes(leaves[side], s.one, D).items():
            s.pos.append((0, 27, 70, 75)[f]*count - 75*masses[f])
        for e, count in sizes(leaves[other], s.one, D).items():
            s.pos.append(e*count-touches[e])
    if minimum is not None:
        s.eq.append(all_cycles-9*twice_cycles)
        s.pos.append(root_cycles-(2*minimum-min(3, minimum))*s.one)
        bound = min(3, minimum) if exact else 3
        s.pos.extend([twice_cycles-root_cycles, root_cycles+bound*s.one-twice_cycles])
    s.eq.extend(balance.values())
    s.pos.extend(single.values())
    s.pos.extend(sets.values())
    s.eq = [f for f in s.eq if any(f.values())]
    s.pos = [f for f in s.pos if any(f.values())]
    return s


def verify(s, dual):
    y, z, cones = dual
    acc = [0]*len(s.ids)

    def add(f, v):
        if type(v) is not int:
            raise ValueError('noninteger multiplier')
        for i, a in f.items():
            acc[i] += v*a

    for f, v in zip(s.eq, y, strict=True):
        add(f, v)
    for f, v in zip(s.pos, z, strict=True):
        if v < 0:
            raise ValueError('negative multiplier')
        add(f, v)
    for block, row in zip(s.blocks, cones, strict=True):
        t, a, b = row
        if t < 0 or t*t < a*a+b*b:
            raise ValueError('outside Lorentz cone')
        for f, v in zip(block, row, strict=True):
            add(f, v)
    upper = acc[0]+648*sum(abs(x) for x in acc[1:])
    if upper >= 0:
        raise ValueError(f'no strict bound: {upper}')
    return upper


if __name__ == '__main__':
    with gzip.open(Path(__file__).with_name('subcubic.json.gz'), 'rt') as stream:
        duals = json.load(stream)
    for case, dual in zip(CASES, duals, strict=True):
        system = build(*case)
        print(case, len(system.ids), 'upper bound', verify(system, dual))
