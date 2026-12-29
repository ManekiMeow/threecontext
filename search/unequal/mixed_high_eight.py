"""An eight leaves at most one seven from a ten into the eleven."""

import gzip
import json
import sys
from itertools import product
from pathlib import Path

from mixed_high_seven import label, local, model, propose, short


def profiles():
    for i, j, k in product(range(4, 7), range(4, 7), range(3, 7)):
        if i > j:
            continue
        for h in range(6):
            n = [0, 8 - i - j + h, 7 - i - k + h, i - h, 7 - j - k + h, j - h, k - h, h]
            n[0] = 11 - sum(n)
            if min(n) >= 0:
                yield tuple(n)


FILE = Path(__file__).with_suffix(".json.gz")


def run(generate=False):
    if generate:
        d = {}
    else:
        with gzip.open(FILE) as f:
            d = json.load(f)
    from mixed_high_leaf import check

    def prove(name, s):
        if generate:
            cert = propose(s)
            if not cert:
                return False
            d[name] = cert
            return True
        if name not in d:
            return False
        check(s, d.pop(name))
        return True

    counts = [0, 0]
    for B in profiles():
        key = label(B)
        if prove(key, model(B)):
            counts[0] += 1
            continue
        for absent, w in local(B):
            if len(w) != 2:
                continue
            if sorted(t.bit_count() for t in w) == [1, 2]:
                continue
            name = key + "-" + label(w)
            if not prove(name, short(B, absent, w)):
                raise ValueError("missing certificate " + name)
            counts[1] += 1
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(d, separators=(",", ":")).encode(), mtime=0)
        )
    elif d:
        raise ValueError("unexpected certificate")
    print(counts, "verified eight-seven-seven tests")


if __name__ == "__main__":
    run("--generate" in sys.argv)
