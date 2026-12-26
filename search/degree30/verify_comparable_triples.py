"""Comparable rows in a triple confined to four columns."""
from collections import Counter
import json
from pathlib import Path

from verify_forest import gram, target
from verify_leaf_triples import check


def cases():
    # The first six cases have only the three confined rows.
    yield from ((3, 5, 15), (3, 12, 15), (3, 7, 15), (3, 14, 15),
                (7, 11, 15), (3, 7, 11))
    for base in ((3, 5, 11), (3, 12, 7), (3, 7, 14)):
        for mask in range(1, 16, 2):
            if base != (3, 7, 14) or mask != 9:
                yield base + (mask,)
        if base == (3, 7, 14):
            yield base + (9, 9)
            # If a fourth row meets column 1, all meetings are now known.
            yield base + (9,)
        # If no further row meets column 1, it is confined to the triple.
        yield base


def local(masks):
    edges = [tuple(j for j in range(4) if k >> j & 1) for k in masks]
    m = len(edges)
    rows = []
    for i, support in enumerate(edges[:3]):
        eq = Counter({("mass", i): 1})
        for j in support:
            eq["edge", i, m+j] -= 1
        rows.append(eq)
    if masks in ((3, 5, 11), (3, 12, 7), (3, 7, 14), (3, 7, 14, 9)):
        eq = Counter({("mass", m): 1})
        for i, support in enumerate(edges):
            if 0 in support:
                eq["edge", i, m] -= 1
        rows.append(eq)
    # The only two extra rows used together both meet column 1.
    # Therefore disjoint listed supports guarantee disjoint full supports.
    return gram(edges), rows, target(m)


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("comparable_triples.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        check(masks, cert, local)
