"""Count coordinates and PSD orders in the base model without assembling its equations."""

from collections import Counter, defaultdict

from profiles import CASES, catalog, sym
from unequal import Bank, View


def sizes(shape, lo=1, hi=12, maximal=True, uniform=False):
    records = catalog(shape, lo, hi, maximal, uniform)
    s = Bank(shape)
    s.exchange()
    variables = len(s.ids)
    grouped = defaultdict(set)
    counts = Counter()
    for entry in records:
        o, dest, edge, n = entry
        d = tuple(q[0] + q[2] + int(edge and side == dest) for side, q in enumerate(n) if side)
        grouped[o, d, dest].add((edge, tuple(q[2] for q in n)))
        if edge:
            variables += 1
            counts[2] += 1
        if entry != min(k for k, _, _ in sym(*entry)):
            continue
        temp = Bank(o)
        p = View(temp, o).pair_block((0, dest), ((0, 1),) if edge else (), n)
        variables += len(temp.ids) - 1
        counts[len(p.g)] += 1
    for o, d in {(o, d) for o, d, _ in grouped}:
        for dest in (0, 1):
            counts[5 + len(grouped[o, d, dest])] += 1
    return (variables, sum(counts.values()), max(counts), sum(k * k * v for k, v in counts.items()))


if __name__ == "__main__":
    print("sizes, coordinates, blocks, largest order, entries")
    for shape in CASES:
        print(shape, *sizes(shape), flush=True)
