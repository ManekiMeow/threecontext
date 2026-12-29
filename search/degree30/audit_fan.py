"""Exact check on the independent indefinite Hermitian sample of audit_minimum."""

from collections import defaultdict
from itertools import permutations

import fan
from audit_minimum import CONTEXTS, ONE, UNIT, E, averages, inner, problem, vector


def run(s):
    gram, *_ = averages(s)
    vals = {}
    for key, p in s.pairs.items():
        for i, row in enumerate(p.g):
            for j, term in enumerate(row):
                if term:
                    ((idx, c),) = term.items()
                    v, rem = divmod(gram[key, i, j], c)
                    assert not rem and vals.setdefault(idx, v) == v

    def val(f):
        return sum(vals[i] * c for i, c in f.items())

    eq = list(fan.equations(s))
    assert all(not val(f) for f in eq)
    g = fan.kernel(s)
    direct = defaultdict(int)
    for ctx in permutations(CONTEXTS):
        vectors = defaultdict(list)
        for f, G in enumerate(ctx):
            for i in G:
                d = tuple(len(E[i].intersection(H)) for H in ctx if H != G)
                h = fan.part(d)
                vectors[f, h, "X"].extend(vector([i]))
                vectors[f, h, "S"].extend(vector([30]))
                if f != 2:
                    vectors[f, h, "C"].extend(vector(E[i].intersection(ctx[2])))
                    vectors[f, h, "N"].extend(vector(E[i].intersection(ctx[1 - f])))
                    vectors[f, h, "P"].extend(vector(ctx[2], i))
        for a, u in vectors.items():
            for b, v in vectors.items():
                if a <= b:
                    direct[a, b] += inner(u, v)
    for k in g.keys() | direct.keys():
        assert val(g[k]) * 60 * UNIT == direct[k] * ONE, (k, val(g[k]), direct[k])
    print("Exact complex identities", len(eq), "equations,", len(g), "Gram entries.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run(problem())
    # Remove four contacts, exercising both orientations of low classes.
    # This second formal example only tests identities.
    import audit_minimum as sample
    from projections import Projected

    s = Projected()
    for i, j in [(1, 16), (1, 26), (3, 18), (5, 25)]:
        E[i].remove(j)
        E[j].remove(i)
    sample.R, sample.I = sample.trial()
    sample.DEGREES = set()
    for ctx in permutations(CONTEXTS):
        for i in ctx[0]:
            sample.DEGREES.add(tuple(len(E[i].intersection(H)) for H in ctx[1:]))
            for a in (0, 1):
                for j in ctx[a]:
                    if i == j:
                        continue
                    cells = sample.cells(ctx, i, j)
                    n = tuple(tuple(len(cells[b, m]) for m in (1, 2, 3)) for b in range(3))
                    key = (0, a), ((0, 1),) if j in E[i] else (), n
                    if key not in s.pairs:
                        s.pairs[key] = s.pair_block(*key)
    assert set(map(fan.part, sample.DEGREES)) == set(range(5))
    run(s)
