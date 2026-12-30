"""Exact finite checks of the weighted pair bound on the Route B graphs."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement

from route_b_examples import check_graph, graph8, graph16


def pair_value(rows, neighbours, graph):
    # A bit records a hit. For both optimizations it suffices to keep
    # inclusion-maximal sets of hits achievable with one or two vertices.
    masks = {0}
    single = {v: sum(1 << i for i, row in enumerate(rows) if v in row)
              for v in neighbours}
    masks.update(single.values())
    for y, w in combinations(neighbours, 2):
        if w in graph[y]:
            assert single[y] & single[w] == 0
            masks.add(single[y] | single[w])
    masks = sorted(m for m in masks if not any(m != t and m | t == t for t in masks))
    bits = [1 << i for i in range(len(rows))]
    uniform = min(Fraction(max((s & mask).bit_count() for mask in masks), s.bit_count())
                  for s in range(1, 1 << len(rows)))

    # Upper bound from a multiset of rows. A lower bound follows from a
    # multiset of selections hitting every row at least the claimed fraction
    # of the time, by averaging against any row distribution.
    def lower(value):
        p, q = value.numerator, value.denominator
        return any(all(sum(bool(bit & mask) for mask in selections) >= p for bit in bits)
                   for selections in combinations_with_replacement(masks, q))

    if lower(uniform):
        return uniform, uniform
    value = Fraction(4, 7)
    assert uniform == Fraction(2, 3) and lower(value)
    assert any(all(sum(bool(mask & bit) for bit in sample) <= 4 for mask in masks)
               for sample in combinations_with_replacement(bits, 7))
    return value, uniform


def check(builder, copies, expected, minimum):
    graph, covers = builder()
    bases = check_graph(graph, covers, copies)
    histogram = Counter()
    caps = {}
    improvements = set()
    for x, z in combinations(sorted(graph), 2):
        if z not in graph[x]:
            continue
        rows = [b for b in bases if x not in b and z not in b]
        lam, uniform = pair_value(rows, graph[x] & graph[z], graph)
        if lam < uniform:
            improvements.add((x, z))
        histogram[lam] += 1
        caps[x, z] = caps[z, x] = (lam / (2 - lam)) ** 2

    values = (0, Fraction(1, 2), Fraction(4, 7), Fraction(2, 3), Fraction(3, 4))
    assert histogram == Counter(dict(zip(values, expected)))
    assert improvements == (set() if copies == 1 else {("021", "330"), ("021", "331")})
    best = min(sum((caps.get((x, z), 0) for z in row), Fraction(0))
               for x in graph for row in bases if x not in row)
    assert best == minimum
    print("Pair counts by optimal lambda:", {str(k): histogram[k] for k in values})
    print("Smallest sum of squared overlap caps on a full row:", best)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the exact checks execute.")
    check(graph8, 1, (26, 128, 0, 60, 2), 0)
    check(graph16, 2, (0, 136, 2, 45, 32), Fraction(2, 9))
