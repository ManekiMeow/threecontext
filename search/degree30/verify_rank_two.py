"""Rebuild the S^3=S system of note 127 and verify a strictly negative upper bound."""

import gzip
import json
from collections import Counter
from pathlib import Path

from verify import residual
from whole import problem

FILE = Path(__file__).with_name("rank_two.json.gz")


def error_cost(s, errors):
    """Integer upper bound for the absolute residual on a genuine realization."""
    by_frequency = Counter()
    groups = Counter()
    ordinary = 0
    for key, i in s.ids.items():
        w = abs(errors.get(i, 0))
        if not w:
            continue
        if key[:2] in (("four", "norm"), ("four", "product")):
            # Distinct representative pairs, keeping destination and side fixed.
            group = key[:2] + (key[2][0],) + key[3:]
        elif key[:2] in (
            ("d19", "square"),
            ("d19", "half_product"),
            ("four", "edge4"),
            ("four", "edge2"),
            ("four", "marked_energy"),
        ):
            group = key[:2]
        elif key[:2] == ("four", "countmat"):
            group = key[:4]  # weight, same or opposite sides
        elif key[:2] == ("four", "swap"):
            group = key[:3] + key[-1:]  # destination, norm or mixed product
        elif key[0] in ("d19", "four", "budget"):
            ordinary += w
            continue
        elif key[0] in ("twice", "moment"):
            ordinary += 10 * w
            continue
        else:
            if key[0] == "energy":
                p = s.pairs[(0, 1), ((0, 1),), key[1]]
                w *= 2
            else:
                p = s.pairs[key[0]]
                w *= 1 if key[1] == "r" else 10
            (r,) = p.r
            if p.r[r] != 1:
                raise ValueError("unexpected frequency")
            by_frequency[r] += w
            continue
        groups[group] = max(groups[group], w)
    # The profiles have total frequency one for each destination.
    for dest in (0, 1):
        count = Counter(next(iter(p.r)) for p in s.rows(dest))
        ordinary += max((by_frequency.pop(r, 0) + m - 1) // m for r, m in count.items())
    if by_frequency:
        raise ValueError("uncounted profile")
    return ordinary + sum(groups.values())


def verify(s, certificate):
    constant, errors = residual(s, certificate)
    error = error_cost(s, errors)
    if constant + error >= 0:
        raise ValueError("no strict separation")
    print(len(s.ids), "variables,", len(s.blocks), "Gram blocks")
    print(f"0 <= weighted sum <= {constant} + {error} = {constant+error} < 0")


if __name__ == "__main__":
    verify(problem(involution=True), json.loads(gzip.decompress(FILE.read_bytes())))
