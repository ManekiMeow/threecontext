"""An exclusion of one leaf and two degree-two rows."""
import json
from pathlib import Path

from verify_degree_two_star import check


def cases():
    """Each case specifies the additional row masks and the closed columns."""
    for pair in ((1, 1), (1, 3), (1, 11), (3, 3), (3, 5), (3, 9),
                 (3, 11), (3, 13), (11, 11), (11, 13), (11, 21)):
        yield pair, ((0,) if pair in ((3, 9), (3, 13)) else ())
    yield (3, 9, 21), ()
    for y in (1, 3, 11):
        for z in ((2, 10, 18) if y == 11 else (2, 10)):
            yield (y, z), (0,)
        yield (y,), (0, 1)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("leaf_pair.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check((*masks, False), cert, initial=(1, 6, 24))
