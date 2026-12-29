"""An exclusion of a leaf nested in a triple at reverse degree five."""
import json
from pathlib import Path

from verify_degree_two_star import local as gram_equations
from verify_leaf_triples import check


def cases():
    """Each case specifies the additional row masks and the closed columns."""
    for prefix in ((1, 3, 3), (1, 3, 5), (3, 3, 3), (3, 3, 5),
                   (1, 1, 1, 1), (1, 1, 1, 3)):
        yield prefix, ()
    for prefix in ((1, 1, 1), (1, 1, 3)):
        yield prefix + (6,), (0,)
        for a in range(3):
            for b in range(3):
                if prefix[-1] == 1 and a < b:
                    continue
                closed = (0,) + ((1,) if a < 2 else ()) + ((2,) if b < 2 else ())
                yield prefix + (2,)*a + (4,)*b, closed


def local(case):
    extra, closed = case
    names, equations, rhs = gram_equations((extra, closed, False), initial=(1, 7))
    # T_0 lies along column 1, orthogonal to P_i for any row i meeting 1.
    for i, mask in enumerate((1, 7) + extra):
        if i and mask & 1:
            names[3*i+2][3] = names[3][3*i+2] = None
            del rhs['mixed', i, 0]
    return names, equations, rhs


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("leaf_nested.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check(masks, cert, local)
