"""Diagnostic for the low-row frequency and group cuts on synthetic rational data.

Use independent row lists to produce the ordered pair statistics. The data
test the budget layer only and make no claim of a GHZ realization.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations

import budget
from model import Form
from projections import Pair, Projected


def templates():
    """Generate the two forests by the size of their intersection."""
    out = {((3, 0),), ((0, 3),)}
    for m in range(4):
        for n in range(4):
            for common in range(min(m, n) + 1):
                if m + n - common > 5:
                    continue
                x = tuple(range(m))
                y = tuple(range(common)) + tuple(range(m, m + n - common))
                for p in ((), *combinations(x, 2)):
                    for q in ((), *combinations(y, 2)):
                        if p and q:
                            if m == 3 and set(x).isdisjoint(q):
                                continue
                            if n == 3 and set(y).isdisjoint(p):
                                continue
                            if m == n == 3 and common < 2:
                                continue
                        out.add(
                            tuple(
                                sorted(
                                    (int(i in x) + int(i in p), int(i in y) + int(i in q))
                                    for i in set(x) | set(y)
                                )
                            )
                        )
    return out


def neighbours(labels):
    out = [None] * 10
    k = 0
    for i, t in enumerate(labels):
        if t == 3:
            out[i] = {0}
        if t == 2:
            out[i] = {k, k + 1}
            k += 1
    k += bool(k)
    for i, t in enumerate(labels):
        if t == 1:
            out[i] = {k, k + 1}
            k += 2
    lows = [r for r in out if r]
    high = iter(set(t) for t in combinations(range(10), 3) if all(not r.issubset(t) for r in lows))
    return [r if r else next(high) for r in out]


def fixture(rows, weight, vals):
    """Build a weighted 10-row example, including a variance test matrix."""
    marks = list(rows) + [(0, 0)] * (10 - len(rows))
    adjacency = [neighbours(labels) for labels in zip(*marks)]
    low = [F(16, 25) if 3 in v else F(1, 6) if min(v) > 0 else F(1, 10) for v in rows]
    u = low + [(1 - sum(low, F())) / (10 - len(rows))] * (10 - len(rows))
    t = [1 - x for x in u]
    # Prescribe <V_i,V_j> = t_i t_j + L_ij with L a Laplacian,
    # L_ii = t_i(1-t_i). Thus the variance and state bounds hold.
    r = [a * b for a, b in zip(t, u)]
    mean = sum(r) / 9
    for i, j in permutations(range(10), 2):
        counts = [(0, 0, 0)]
        for adj in adjacency:
            a, b = adj[i], adj[j]
            counts.append((len(a - b), len(b - a), len(a & b)))
        edge_weight = (r[i] + r[j] - mean) / 8
        assert edge_weight >= 0
        row = vals[tuple(counts)]
        row[0] += weight / 90
        row[1] += weight * t[i] / 81
        row[2] += weight * t[j] / 81
        row[3] += weight * (t[i] * t[j] - edge_weight) / 648
    return dict(zip(marks, u))


def check():
    all_rows = templates()
    assert len(all_rows) == 95 and all_rows == set(budget.patterns())
    base = sorted(all_rows)
    mirror = lambda rows: tuple(sorted((b, a) for a, b in rows))
    mult = {rows: 1 + base.index(min(rows, mirror(rows))) for rows in base}
    q = {r: F(k, sum(mult.values())) for r, k in mult.items()}
    vals = defaultdict(lambda: [F()] * 4)
    d = {rows: fixture(rows, q[rows], vals) for rows in base}
    s = Projected()
    data = {0: F(1)}
    for counts, v in vals.items():
        variables = [s.var("test", counts, i) for i in range(4)]
        for w, z in zip(variables, v):
            data[next(iter(w))] = z
        g = [[Form() for _ in range(5)] for _ in range(5)]
        g[1][1], g[2][2], g[3][4] = variables[1:]
        pr = {(0, 1, 1): 3, (1, 2, 2): 4}
        s.pairs[counts] = Pair(counts, (0, 0), (), variables[0], g, [], pr)
    budget.apply(s)
    for name, i in s.ids.items():
        if name[0] == "budget":
            _, rows, mark = name
            data[i] = q[rows] * (d[rows][mark] if mark else 1)
    assert len(data) == len(s.ids)
    evaluate = lambda f: sum(data[i] * x for i, x in f.items())
    assert all(evaluate(f) == 0 for f in s.eq)
    assert all(evaluate(f) >= 0 for f in s.pos)
    errors = {i: (i * 37 % 991) - 423 for key, i in s.ids.items() if key[0] == "budget"}
    assert sum(abs(e) * data[i] for i, e in errors.items()) <= budget.cost(s, errors)
    print(
        f"{len(all_rows)} templates, {len(vals)} observed profiles, "
        f"{len(s.eq)} equations, {len(s.pos)} inequalities"
    )


def controls():
    """Each bad deficit distribution satisfies the one-row bounds and total."""
    for x, y, labels, a, b in [
        (3, 1, 1, 96, 70),  # triple plus one
        (2, 1, 2, 68, 69),  # two-edge path
        (2, 3, 1, 67, 220),  # two disjoint pairs
    ]:
        rows = ((labels, 0),) * x + ((0, 1),) * y
        d = {
            (labels, 0): F(a, 1000),
            (0, 1): F(b, 1000),
            (0, 0): F(1000 - x * a - y * b, 1000 * (10 - x - y)),
        }
        q = Form({0: 1})
        cuts = budget.inequalities(rows, q, {v: x * q for v, x in d.items()})
        assert min(f.get(0, 0) for f in cuts) < 0
    print("Three conditional deficit violations detected.")


if __name__ == "__main__":
    check()
    controls()
