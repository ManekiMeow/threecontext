"""Comparable lists differing by one element in a ten."""

import gzip
import json
from pathlib import Path

from pair_five import partition
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    x = None
    pair = (1, 1, 8)
    triple = (1, 1, 1, 7)
    s = partition(pair, (x, 1, 0, x), (x, 0, x, x))
    s.pos.append(25 * (s.var("p", 0) + s.var("p", 1)) - 4 * s.one)
    yield "one side", s
    s = partition(pair, (x, 1, 0, x), (x, 0, 1, x))
    s.pos.append(1000 * (s.var("p", 0) + s.var("p", 1)) - 146 * s.one)
    yield "two sides", s
    yield "chain", partition(triple, (x, 0, 0, 0, x, 0, 1, x), (x, x, 0, x, 0, 0, 0, x))
    yield (
        "reversed chain",
        partition(triple, (x, 0, 0, 0, x, 0, x, x), (x, 1, 0, x, 0, 0, 0, x)),
    )
    yield (
        "two supersets",
        partition(triple, (x, 0, 1, 0, 1, 0, 0, x), (x, x, 0, x, 0, x, 0, x)),
    )
    yield (
        "two subsets",
        partition(triple, (x, 0, x, 0, x, 0, x, x), (x, 0, 0, 1, 0, 1, 0, x)),
    )
    yield (
        "two supersets without singleton 1",
        partition(triple, (x, 0, 1, 0, x, 0, 0, x), (x, 0, 0, x, 0, x, 0, x)),
    )
    s = partition(pair, (x, 1, 1, x), (x, 1, 1, x))
    s.pos.append(200 * (s.var("p", 0) + s.var("p", 1)) - 37 * s.one)
    yield "four singletons", s
    add = (x, 1, 1, 0, 1, 0, 0, x)
    delete = (x, 0, 0, 1, 0, 1, 1, x)
    yield "three deletions both sides", partition(triple, delete, delete)
    yield "three deletions one side", partition(triple, add, delete)


def check(s, cert):
    c, r = residual(s, cert)
    if c + 10 * sum(map(abs, r.values())) >= 0:
        raise ValueError("bad residual")


def generate():
    from generate import round_dual, solve

    for name, s in cases():
        print(name, flush=True)
        a = solve(s)
        cert = round_dual(s, a)
        check(s, cert)
        yield cert


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        for (name, s), cert in zip(cases(), json.load(f), strict=True):
            check(s, cert)
            print("verified", name)
