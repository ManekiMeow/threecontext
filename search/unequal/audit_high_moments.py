"""Reproduce the high-degree population rows directly from the pair catalogue.

Uses neither joint_population.rows nor model indexing helpers on the reference
side. Always put the class carrying the mass mark first, even when its physical
context has larger index. Thus the cross-context terms are also checked in
the order opposite to the one used to construct the population products.
Run with python3 -B -S audit_high_moments.py in search/unequal.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations
from math import gcd

from check_high_profiles import profiles


SIZE = (10, 10, 11)
ONE = ("one",)


def reduced(row):
    return {k: v for k, v in row.items() if v}


def primitive(row):
    items = sorted(reduced(row).items(), key=lambda p: repr(p[0]))
    divisor = gcd(*(v for k, v in items)) * (-1 if items[0][1] < 0 else 1)
    return tuple((k, v // divisor) for k, v in items)


def add(*summands):
    result = Counter()
    for mul, vector in summands:
        for i, coef in vector.items():
            result[i] += mul * coef
    return reduced(result)


def rootcoord(order, d, mark):
    a, b, c = order
    key = min((order, d), ((a, c, b), d[::-1]))
    return ("spectral", "root", ("r", "t")[mark], *key)


@cache
def paircoord(o, dest, edge, cells, mark):
    """Canonical sampling position, including endpoint-exchanging symmetries."""
    names = []
    for order in permutations(range(3)):
        for i in [0, 1]:
            j = 1 - i
            if (order[0], order[dest]) != ((0, dest)[i], (0, dest)[j]):
                continue
            sizes = tuple(o[t] for t in order)
            masks = tuple((cells[t][i], cells[t][j], cells[t][2]) for t in order)
            where = ((0, dest), ((0, 1),) if edge else (), masks)
            loc = "r" if mark == "r" else int(i != mark)
            names.append((sizes, where, loc))
    return min(names)


def symbols(s):
    """Identify exchanged marks only when a model equality certifies it."""
    names = {0: ONE}
    for key, index in s.ids.items():
        if len(key) == 3 and isinstance(key[0], tuple) and key[2] in ("r", 0, 1):
            o, (ends, edges, cells), mark = key
            names[index] = paircoord(o, ends[1], bool(edges), cells, mark)
        elif key[:2] == ("spectral", "root") and key[2] in ("r", "t"):
            names[index] = key
    first = {}
    equal = {frozenset(reduced(r)) for r in s.eq if sorted(reduced(r).values()) == [-1, 1]}
    for i, name in names.items():
        j = first.setdefault(name, i)
        if i != j and frozenset((i, j)) not in equal:
            raise ValueError(f"unjustified identification of {i} and {j}")

    def convert(row):
        out = Counter()
        for index, value in row.items():
            if value:
                out[names[index]] += value
        return reduced(out)

    equations = set()
    for row in s.eq:
        if all(not v or i in names for i, v in row.items()):
            expr = convert(row)
            if expr:
                equations.add(primitive(expr))
    return convert, equations


def direct(domain, equations):
    # First verify both root marginals from ordered pairs in one context.
    singles = defaultdict(Counter)
    tables = defaultdict(list)
    for o, dest, edge, cells in domain:
        i = cells[1][0] + cells[1][2] + int(edge)
        j = cells[2][0] + cells[2][2]
        degree = i, j
        other = max(cells[t][1] + cells[t][2] + int(edge and t == 0)
                    for t in range(3) if t != dest)
        tables[o, dest].append((degree, other, edge, cells))
        if dest == 0:
            for k, mark in enumerate(("r", 0)):
                singles[o, degree, k][paircoord(o, dest, edge, cells, mark)] += 1
    for (o, d, k), row in singles.items():
        row[rootcoord(o, d, k)] -= 1 + k
        if primitive(row) not in equations:
            raise ValueError(("root equation", o, d, k))

    # Keys x,d use physical context indices. For the other event we only
    # need the larger degree, which is invariant under every ordering.
    U = {}
    pair = defaultdict(Counter)
    for x, a in enumerate(SIZE):
        targets = sorted({0, 1, 2} - {x})
        for y in range(3):
            loc = [x, *targets] if x == y else [x, y, 3 - x - y]
            sizes = tuple(SIZE[i] for i in loc)
            dest = int(y != x)
            for d, h, edge, cells in tables[sizes, dest]:
                degree = d if loc[1] == targets[0] else d[::-1]
                for k, mark in enumerate(("r", 0)):
                    key = (x, degree, k)
                    if not dest:
                        U[key] = {rootcoord(sizes, d, k): a * (1 + k)}
                    name = paircoord(sizes, dest, edge, cells, mark)
                    pair[key, h][name] += a * (SIZE[y] - int(not dest))

    labels = sorted((x, d) for x, d, k in U if k == 0)
    one = {ONE: 1}
    count = {}
    square = {}
    rows = []
    for g, w in (("e", (1, 1)), ("f", (0, 1)), ("sum", (1, 2))):
        weight = {3: 0, 4: 0, 5: 0, 6: w[0], 7: w[1]}
        count[g] = add(*[(weight[max(d)], U[x, d, 0]) for x, d in labels])
        # Include the diagonal partner explicitly.
        marked = {key: add((weight[max(key[1])], U[key]),
                           (w[0], pair[key, 6]), (w[1], pair[key, 7]))
                  for key in U}
        square[g] = add(*[(weight[max(d)], marked[x, d, 0]) for x, d in labels])
        if g == "f":
            continue
        mu, nu = (1, -1) if g == "e" else (-1, 4)
        rows.append(add((mu, count[g]), (nu, one)))
        for x, d in labels:
            n, t = [add((mu, marked[x, d, k]), (nu, U[x, d, k])) for k in (0, 1)]
            rows.extend([n, t, add((10, n), (-9, t))])
    for g in ("e", "f", "sum"):
        for k in (1, 2, 3):
            rows.append(add((1, square[g]), (-(2 * k + 1), count[g]), (k * (k + 1), one)))
    rows.append(add((-1, square["sum"]), (5, count["sum"]), (-4, one)))
    print(len(singles), "root marginals,", len(labels), "physical classes")
    return rows


def main():
    domain = profiles()
    import unequal
    import joint_high
    import joint_spectral
    s = unequal.build(SIZE, domain, twice=True, star=True)
    for o in s.views:
        joint_spectral.couple(s, o)
    first = len(s.pos)
    joint_high.moments(s)
    convert, equations = symbols(s)
    expected = direct(domain, equations)
    for i, (row, want) in enumerate(zip(s.pos[first:], expected, strict=True)):
        got = convert(row)
        if got != want:
            raise ValueError(("population row", i, list(add((1, got), (-1, want)).items())[:3]))
    print(len(expected), "population rows agree on", len(domain), "ordered profiles.")


if __name__ == "__main__":
    main()
