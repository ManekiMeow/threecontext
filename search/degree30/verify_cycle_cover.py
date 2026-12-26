"""Signed coverage of the remaining seven rows."""
from collections import Counter
import json
from pathlib import Path

from verify_forest import gram, target
from verify_leaf_triples import check
from verify_two_hall import leading_minors


def cases():
    yield from ((3, 5, 14, 15), (3, 13, 14, 15), (7, 11, 13, 15),
                (7, 11, 13, 7))


def local(masks):
    edges = [tuple(j for j in range(4) if k >> j & 1) for k in masks]
    m = len(edges)
    rows = []
    for i, support in enumerate(edges[:3]):
        eq = Counter({("mass", i): 1})
        for j in support:
            eq["edge", i, m+j] -= 1
        rows.append(eq)
    return gram(edges), rows, target(m)


def signed(masks, data):
    check(masks, data, local)
    lower = data[2]
    n = len(lower)
    matrix = [[lower[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]
    det = list(leading_minors(matrix))[-1]
    minor = list(leading_minors([r[1:] for r in matrix[1:]]))[-1]
    q = [2*sum(matrix[9+a][3*(4+j)+b] for a, b in ((1, 2), (2, 1), (2, 2)))
         for j in range(4) if masks[3] >> j & 1]
    if min(q) <= 0 or 800*9*det <= sum(q)*minor:
        raise ValueError("insufficient coverage bound")


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("cycle_cover.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        signed(masks, cert)
