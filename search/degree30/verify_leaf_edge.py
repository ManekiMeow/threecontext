"""An exclusion of one leaf and one degree-two row."""
from itertools import combinations_with_replacement
import json
from pathlib import Path

from verify_degree_two_star import check


def cases():
    """Each case specifies the additional row masks and the closed columns."""
    for k in (4, 3, 2, 1):
        for prefix in combinations_with_replacement((1, 3, 5), k):
            diff = prefix.count(3) - prefix.count(5)
            if diff < 0:  # swap columns 2 and 3
                continue
            if k == 4:
                yield prefix, ()
                continue
            cap = 2 if k == 3 else 3
            for a in range(cap, -1, -1):
                for b in range(cap, -1, -1):
                    if diff == 0 and a < b:
                        continue
                    closed = (0,) + ((1,) if a < cap else ()) + ((2,) if b < cap else ())
                    yield prefix + (2,)*a + (4,)*b, closed


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("leaf_edge.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check((*masks, False), cert, initial=(1, 6))
