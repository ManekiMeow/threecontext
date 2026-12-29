"""Verify the wider relative interval exclusion for (10,10,11)."""

import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from pathlib import Path

import fans
from local import SHAPE, verdict
from profiles import sym
from robust import pair, fan

FILE = Path(__file__).with_suffix(".json.gz")
D = 200
TYPES = ((3, 3), (3, 4), (3, 5), (4, 3), (4, 4), (5, 3))
DOUBLE = {((3, 4), (4, 3)), ((3, 4), (4, 4)), ((3, 5), (4, 3)), ((4, 3), (4, 4)), ((4, 4), (4, 4))}


def sector(shape, degrees):
    """Minimum of the reciprocal sum on a box with a positive remainder."""
    a, b, c = shape
    x, y = [(Q(k * (D - 1), n * D), Q(k * (D + 1), n * D)) for n, k in zip((b, c), degrees)]
    for i, j in product((0, 1, None), repeat=2):
        u = 0 if i is None else x[i]
        v = 0 if j is None else y[j]
        w = (Q(1) - u - v) / (1 + (i is None) + (j is None))
        u = u or w
        v = v or w
        if (
            w > 0
            and x[0] <= u <= x[1]
            and y[0] <= v <= y[1]
            and (1 / u + 1 / v + 1 / w) * (D - 1) <= D * a
        ):
            return True
    return False


def inputs():
    low = Q(D - 1, D)
    if not (low / 10 > Q(2209, 23425) and low / 11 > Q(1, 25) and 2 * low / 11 > Q(8, 45)):
        raise ValueError("simplex, leaf or chain")
    for d in product(range(3, 10), range(3, 11)):
        if sector(SHAPE, d) and d not in TYPES:
            raise ValueError("ten", d)
    for d in product(range(2, 10), repeat=2):
        if sector((11, 10, 10), d) and max(d) > 5:
            raise ValueError("eleven", d)


def entries():
    for d, e in combinations_with_replacement(TYPES, 2):
        for m, n in product(*[range(min(a, b)) for a, b in zip(d, e)]):
            y = (d[0] - m, e[0] - m, m)
            z = (d[1] - n, e[1] - n, n)
            if sum(y) <= 10 and sum(z) <= 11:
                yield (d, e, m, n), (SHAPE, 0, False, ((0, 0, 0), y, z))


def models():
    inputs()
    live = set()
    for (d, e, m, n), q in entries():
        if (yield "pair", pair(q, D, complement=True)):
            continue
        if (m, n) == (0, 0) or (min(m, n) >= 2 and ((m, n) != (2, 2) or (d, e) not in DOUBLE)):
            raise ValueError("common counts", d, e, m, n)
        if e == (5, 3) and (d == e or n != 1):
            raise ValueError("five", d, e, m, n)
        if n == 1:
            yield "two", pair(q, D, complement=True, two=True)
        live.update(t[0] for t in sym(*q))
    for (center, e, f), b, c in sorted(fans.triples(live)):
        if center == (4, 4):
            if (4, 3) not in (e, f):
                if (3, 4) in (e, f):
                    continue
                h = b[5] + b[6]
                if e == f == (4, 4) and h == c[5] + c[6] and (h, b[6], c[6]) in fans.ALLOWED:
                    continue
        elif center == (4, 3):
            continue
        yield "triple", fan(3, b, c, D)
    for b, c in sorted(fans.stars()):
        yield "star", fan(4, b, c, D)


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    i = 0
    it = models()
    good = None
    while True:
        try:
            kind, s = it.send(good)
        except StopIteration:
            break
        if create:
            ans = solve(s)
            cert = round_dual(s, ans) if ans.z[0] < -1e-8 else None
            if cert is not None and not verdict(s, cert):
                cert = None
            data.append(cert)
        cert = data[i]
        good = cert is not None
        if good:
            if not verdict(s, cert):
                raise ValueError("bad certificate", i)
            counts[kind] += 1
        elif kind != "pair":
            raise ValueError("missing certificate", i, kind)
        else:
            counts["open pair"] += 1
        i += 1
    if i != len(data):
        raise ValueError("unused data")
    print("relative radius 1/%d" % D, dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
