"""Rebuild the Q=81/4 relaxation and check a strictly separating integer dual."""

import gzip
import json
from collections import Counter
from pathlib import Path

import boundary
import coupled
import curvature
import d19
import fan
import fastcancel
import marginals
import twice
import variance19
import wedges
from budget import cost
from verify import residual
from whole import DEGREES, Whole

FILE = Path(__file__).with_name("upper_endpoint.json.gz")


def problem():
    s = Whole()
    s.build([d for d in DEGREES if min(d) >= 2 and max(d) <= 6])
    twice.apply(s)
    marginals.capacity(s)
    marginals.counts(s)
    d19.apply(s, dimension19=True, enhanced=True)
    variance19.apply(s, enhanced=True)
    coupled.apply(s, dim=True)
    wedges.apply(s)
    curvature.apply(s)
    boundary.apply(s)
    boundary.pair(s)
    fastcancel.apply(s, boundary=True)
    fan.apply(s, gram=False)
    return s


def verify(s, certificate):
    constant, errors = residual(s, certificate)
    # Use the same crude bound 10 for ordinary entries, but weight
    # entries on disjoint profiles by their sampling frequencies.
    special = Counter()
    err = Counter()
    total = cost(s, errors)
    for key, i in s.ids.items():
        w = abs(errors.get(i, 0))
        if not w or key[0] == "budget":
            continue
        if key[0] == "four" and key[1] in (
            "norm",
            "product",
            "mix",
            "path_mix",
            "path_norm",
        ):
            b = key[:2] + (key[2][0],) + key[3:]
            special[b] = max(special[b], w)
        elif key[:2] in [
            ("d19", "square"),
            ("d19", "half_product"),
            ("four", "edge4"),
            ("four", "edge2"),
        ]:
            special[key[:2]] = max(special[key[:2]], w)
        elif key[0] in ("d19", "four", "twice", "moment"):
            total += 10 * w
        else:
            if key[0] == "energy":
                p = s.pairs[(0, 1), ((0, 1),), key[1]]
            elif key[0] == "through":
                dest, n = key[1]
                p = s.pairs[(0, dest), (), n]
            else:
                p = s.pairs[key[0]]
            (r,) = p.r
            if p.r[r] != 1:
                raise ValueError("unexpected frequency")
            err[r] += w * 10
    total += 10 * sum(special.values())
    for dest in [0, 1]:
        count = Counter(next(iter(p.r)) for p in s.rows(dest))
        total += max((err[i] + m - 1) // m for i, m in count.items())
    print(len(s.ids), "variables,", len(s.blocks), "Gram blocks")
    if constant + total >= 0:
        raise ValueError("no strict separation")
    print(f"0 <= weighted sum <= {constant} + {total} = {constant + total} < 0")


if __name__ == "__main__":
    verify(problem(), json.loads(gzip.decompress(FILE.read_bytes())))
