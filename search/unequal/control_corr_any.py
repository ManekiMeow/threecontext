"""Direct combinatorial controls on H33 and two maximal circular supports."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from types import SimpleNamespace

import joint_corr_any as corr
import joint_correlation
from control import Data, h33
from unequal import Form


def circular(k):
    """Three cyclic copies of size 3k-1, all degrees k."""
    n = 3 * k - 1
    C = [set(range(l * n, (l + 1) * n)) for l in range(3)]
    E = [set() for _ in range(3 * n)]
    for i, j, base in ((0, 1, 0), (0, 2, 0), (1, 2, k)):
        for u in C[i]:
            for b in range(k):
                v = j * n + (u + base + b) % n
                E[u].add(v)
                E[v].add(u)
    return SimpleNamespace(C=C, E=E)


def observe(data):
    from projections import Pair

    E = data.E
    all_views = defaultdict(lambda: [[], []])
    for ctx in permutations(map(set, data.C)):
        views = all_views[tuple(map(len, ctx))]
        assert len({frozenset(E[i] & ctx[1]) for i in ctx[0]}) == len(ctx[0])
        for dest in (0, 1):
            for i, j in product(ctx[0], ctx[dest]):
                if i == j:
                    continue
                edge = j in E[i]
                if dest:
                    assert edge != bool(E[i] & E[j])
                counts = []
                for Z in ctx:
                    U, V = Z & E[i] - {j}, Z & E[j] - {i}
                    counts.append((len(U - V), len(V - U), len(U & V)))
                p = Pair(
                    tuple(counts),
                    (0, dest),
                    ((0, 1),) if edge else (),
                    Form(),
                    [],
                    [],
                    {},
                )
                views[dest].append(p)

    for views in all_views.values():
        for rows in views:
            for p in rows:
                p.r = Form({0: Fraction(1, len(rows))})
    return SimpleNamespace(
        views={o: SimpleNamespace(rows=g.__getitem__) for o, g in all_views.items()}
    )


def check(data):
    s = observe(data)
    for o in s.views:
        d, e, _ = corr.limits(s, o)
        if max(d, e) <= 4:
            assert joint_correlation.cut(s, o).get(0, 0) >= 0
        for double, k in product([False, True], range(-5, 7)):
            assert corr.cut(s, o, k, double).get(0, 0) >= 0
    print(tuple(map(len, data.C)), "passes", flush=True)


def coefficients():
    """Verify the two scalar estimates and the discrete convexity."""
    for m in range(3, 12):
        for z in range(m + 1):
            first = z * (m + 1 - 2 * z) + (z * (z - 1) if z >= 3 else 0)
            assert first >= (2 * (z == 1) if m == 3 else (m - z if z else 0))
            second = 2 * z * (m - z) + 4 * (z >= 3)
            assert second >= 4 * (z > 0)
    value = [0 if z < 3 else z * (z - 1) for z in range(12)]
    assert all(2 * b <= a + c for a, b, c in zip(value, value[1:], value[2:]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    coefficients()
    for data in Data(*h33()), circular(4), circular(6):
        check(data)
