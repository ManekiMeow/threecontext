"""Independent pair domain for (10,10,11) with all directed degrees >= 3.

From search/unequal run
  PYTHONPATH="$PWD" python3 -B -S check_high_profiles.py

The construction uses no model filters, cap tables, pruning or orbit reduction.
It generates necessary local profiles, without claiming their joint feasibility.
The final comparison imports the production domain only after reconstruction.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import permutations, product


def degrees(b, c, upper):
    """Two lists of one root. The complements have size >= 4 by distinctness."""
    for i, j in product(range(3, upper + 1), repeat=2):
        if b - i >= 4 and c - j >= 4 and (b - i) + (c - j) >= 11:
            yield i, j


def intersections(size, left, right):
    """All possible intersection sizes of two subsets of a common target."""
    return range(max(0, left + right - size), min(left, right) + 1)


def fits(outside, common, other_size):
    """The common list must have distinct lists inside the outside positions."""
    if not common:
        return True
    # size three permits only one list; the other bound is strict expansion
    # of the zero rectangle (the union in one target) x (the common list).
    return outside >= 3 + int(common > 1) and outside + other_size - common >= 11


def same(b, c, i, j, k, l):
    for m, n in product(intersections(b, i, k), intersections(c, j, l)):
        # Equal lists permit merging. An inclusion reverses at the other target.
        if i == m == k or j == n == l:
            continue
        if (m == i) != (n == l) or (m == k) != (n == j):
            continue
        if fits(b - i - k + m, n, c) and fits(c - j - l + n, m, b):
            yield ((0, 0, 0), (i - m, k - m, m), (j - n, l - n, n))


def across(a, b, c, i, j, k, l):
    for h in intersections(c, j, l):
        # A nonedge xy needs a common C-neighbor. If x misses four B
        # positions including y, each C-neighbor of x missing y has a
        # B-list confined to the remaining three. At most one via merger.
        edge = h == 0
        if not edge and ((b - i == 4 and j - h > 1) or (a - k == 4 and l - h > 1)):
            continue
        yield edge, ((0, k - edge, 0), (i - edge, 0, 0), (j - h, l - h, h))


def profiles(upper=7):
    out = set()
    for order in sorted(set(permutations((10, 10, 11)))):
        a, b, c = order
        for i, j in degrees(b, c, upper):
            for k, l in degrees(b, c, upper):
                for cells in same(b, c, i, j, k, l):
                    out.add((order, 0, False, cells))
            for k, l in degrees(a, c, upper):
                for edge, cells in across(a, b, c, i, j, k, l):
                    out.add((order, 1, edge, cells))
    return out


def check(upper):
    wanted = profiles(upper)
    from joint_screen import screened

    observed = screened(3, upper)
    if wanted != observed:
        for label, diff in (("missing", wanted - observed), ("extra", observed - wanted)):
            print(label, len(diff), sorted(diff)[:3])
        raise ValueError("production domain disagrees with reconstruction")
    counts = Counter(dest + int(edge) for _, dest, edge, _ in wanted)
    print(
        f"degrees 3..{upper}: {len(wanted)} ordered profiles agree"
        f" ({counts[0]} same, {counts[1]} cross nonedges, {counts[2]} cross edges)"
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--upper", type=int, choices=range(4, 8), default=7)
    check(parser.parse_args().upper)
