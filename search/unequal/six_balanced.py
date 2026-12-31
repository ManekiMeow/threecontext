"""Companions of a degree-six row between two tens. See SIX_BALANCED.md."""

import gzip
import json
from itertools import combinations_with_replacement, product
from pathlib import Path

from three_by_four import check, system


FILE = Path(__file__).with_suffix(".json.gz")
BALANCED = (0, 1, 1, 1, 1, 1, 1, 0)


def profiles():
    """Counts of the six columns by their masks on the companions alone."""
    # Two companions meeting at least three times. Each has a private column.
    for common in (3, 4):
        for a in range(1, 6 - common):
            for b in range(1, a + 1):
                unused = 6 - common - a - b
                if unused >= 0:
                    yield (unused, a, b, common)

    # Three companions. Pair i is the intersection of the other two lists.
    for degrees in combinations_with_replacement((5, 4, 3), 3):
        if degrees == (4, 4, 4):
            continue  # The three rows would sum to twice the six.
        for pairs in product((1, 2), repeat=3):
            labels = list(zip(degrees, pairs))
            if labels != sorted(labels, reverse=True):
                continue
            for common in range(min(pairs) + 1):
                counts = [0] * 8
                counts[7] = common
                for i, (degree, pair) in enumerate(labels):
                    counts[7 ^ (1 << i)] = pair - common
                    counts[1 << i] = degree - (sum(pairs) - pair) + common
                counts[0] = 6 - sum(counts)
                if min(counts) >= 0:
                    yield tuple(counts)


def matrices(profile):
    """Use the lowest mask bit for z and the higher bits for companions."""
    marks = {4: 3, 8: 4}[len(profile)]
    counts = [0] * (1 << marks)
    counts[0] = 4
    counts[1::2] = profile
    size, eq, pos = system(counts, marks=marks)
    if profile == BALANCED:
        # State in slot 0, the four weighted event vectors in slots 1,4,7,10.
        # Test 20 p(S) >= 7, symmetrizing as in three_by_four.system.
        w = [0] * size
        w[0] = -7
        for i in range(marks):
            w[1 + 3 * i] = 20
        pos.append(
            [
                x * (j == 0) + y * (i == 0)
                for i, x in enumerate(w)
                for j, y in enumerate(w)
            ]
        )
    return size, eq, pos


def run():
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    tests = list(profiles())
    if (
        len(tests) != 20
        or len(set(tests)) != 20
        or BALANCED not in tests
        or sum(len(c) == 4 for c in tests) != 3
    ):
        raise ValueError("unexpected list profiles")
    expected = {"".join(map(str, c)): c for c in tests}
    if set(data) != set(expected):
        raise ValueError("certificate inventory does not match the profiles")
    for key, counts in expected.items():
        check(*matrices(counts), data[key])
    print("3 pair exclusions, 16 triple exclusions, balanced mass below 7/20")


if __name__ == "__main__":
    run()
