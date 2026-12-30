"""Exact proper-clique failures of the two restricted endpoint tables."""

from fractions import Fraction as F
from itertools import combinations_with_replacement as repeats
from math import comb
from pathlib import Path
import json


def key(*xs):
    return tuple(sorted(xs))


def union(p):
    return p[0] + p[1] - p[2]


def evaluate(filename, m, clones, expected):
    src = json.loads(Path(__file__).with_name(filename).read_text())
    sizes = (1, 3, 5)
    assert src["m"] == m and tuple(src["L"]) == sizes
    pairs = [
        (a, c, i, s)
        for a, c in repeats(sizes, 2)
        for i in range(max(0, a + c - m), min(a, c) + 1)
        for s in (0, 1)
    ]
    keys = [k for l in (1, 2, 3) for k in repeats(sizes, l) if sum(k) <= m]
    keys += [(p, q) for p, q in repeats(pairs, 2) if union(p) + union(q) <= m]
    assert len(keys) == len(set(keys)) == len(src["data"])
    v = dict(zip(keys, [F(a, src["den"]) for a in src["data"]]))

    d = sum(comb(m, b) * k for b, k in zip(sizes, clones))
    size_c = 4 * (
        (1 + 3 * (m - 3)) * clones[1]
        + (3 * comb(m - 3, 3) + comb(m - 3, 2)) * clones[2]
    )
    assert size_c < d
    scale = F(3 * d, comb(m, 3) * clones[1])
    whole = scale * (v[1, 3] + 2 * v[1, 1, 3])
    removed = F(0)
    for t in (0, 1):
        for j in (0, 1):
            q = (1, 1, j, t)
            for e in (3, 5):
                for i in (2, 3):
                    same = v[key((3, e, i, 1), q)]
                    other = v[key((3, e, i, 0), q)]
                    removed += scale * (2 - t) * (same + (1 + t) * other)
    assert whole - removed == expected < 0
    print(
        f"m={m}, d={d}, |C|={size_c}, M(x,I)={whole}, "
        f"M(x,C)={removed}, M(x,R_C)={whole-removed}"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    evaluate("cert11_69.json", 11, (69, 7, 1), F(-11162, 546875))
    evaluate("cert13_55.json", 13, (55, 9, 1), F(-431, 150000))
