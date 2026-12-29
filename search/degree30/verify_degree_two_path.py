"""An exclusion of a three-edge path among degree-two neighbourhoods."""
from itertools import combinations_with_replacement
import json
from pathlib import Path

from verify_degree_two_star import check


def cases():
    # Extra masks that meet central column 2. Reverse the path for column 3.
    for mask in (7, 14, 15):
        yield (mask,), ()
    for pair in combinations_with_replacement((2, 3, 6, 10, 11), 2):
        if any(m in (3, 6, 11) for m in pair):
            yield pair, ()
    yield (3,), (1,)
    yield (11,), (1,)
    centers = (1, 2)
    yield (6,), centers
    for triple in combinations_with_replacement((2, 10), 3):
        yield triple, ()

    # All remaining contacts in the central columns are in disjoint
    # rows, up to two per column. Label the larger group by column 2.
    for left in combinations_with_replacement((2, 10), 2):
        for size in (0, 1, 2):
            for right in combinations_with_replacement((4, 5), size):
                if size == 2 and left.count(2) > right.count(4):
                    continue
                yield left + right, centers

    # Both central columns have at most one extra contact.
    plus1 = (0, 1, 2)
    plus4 = (1, 2, 3)
    for extra in ((), (4,), (2, 4), (2, 5)):
        yield extra + (1,), centers
        yield extra + (9,), centers
        yield extra, plus1
    yield (5,), plus4
    yield (5, 9), centers
    yield (5, 8, 8), centers
    yield (5, 8), plus4
    yield (10, 5, 9), centers
    yield (10, 5), plus1
    yield (10, 5, 1, 8), centers


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("degree_two_path.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check((*masks, False), cert, initial=(3, 6, 12))
