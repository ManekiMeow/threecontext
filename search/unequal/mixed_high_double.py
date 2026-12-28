"""Exclude a two-step start with lists {1} and {1,2} opposite two tens."""

import gzip
import json
import sys
from pathlib import Path

from mixed_high_leaf import check, model

FILE = Path(__file__).with_suffix(".json.gz")

REFINE = {(3, 4, 3, 0), (4, 3, 3, 0)}
FLOOR = (27, 1000)
CEILING = (553, 20000)


def counts():
    for a0 in range(1, 11):
        for a1 in range(11 - a0):
            for a2 in range(11 - a0 - a1):
                a3 = 10 - a0 - a1 - a2
                if min(a1, a2) + a3 > 0:
                    yield a0, a1, a2, a3


def cases():
    for n in counts():
        if n in REFINE:
            yield n, None, model(n, second=True, bound=CEILING)
            k = sum(x > 0 for x in (n[0] - 1, *n[1:]))
            for i in range(1, k + 1):
                yield n, i, model(n, second=True, light=i, bound=FLOOR)
        else:
            yield n, None, model(n, second=True, bound=FLOOR)


def generate():
    from generate import round_dual, solve

    certs = []
    for n, i, s in cases():
        for refine in (False, True):
            try:
                cert = round_dual(s, solve(s, refine=refine))
                check(s, cert)
                certs.append(cert)
                break
            except ValueError:
                continue
        else:
            raise ValueError((n, i))
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    for (_, _, s), cert in zip(cases(), certs, strict=True):
        check(s, cert)
    print(len(certs), "verified two-neighbour inequalities")


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
