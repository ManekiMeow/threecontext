"""At most one high row in either direction out of a ten at 31."""

import gzip
import json
import sys
from pathlib import Path

from mixed_high import check, masks
from mixed_high_budget import render
from pair_five import partition
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")


def coarse(k, l, a, b):
    # Each side in mask order 0,1,2,3 (x has bit 1, y bit 2).
    s = partition((1, 1, 8), (3 - b, b, 8 - k + b, k - b), (3 - a, 7 - l + a, a, l - a))
    s.pos.append(2 * s.one - 27 * s.var("p", 0))
    s.pos.append(
        191 * s.one - 5000 * s.var("p", 1) if l == 1 else s.one - 16 * s.var("p", 1)
    )
    return s


def exact(X, Y, shared):
    def lists(M):
        labels = [0, 3] if shared else range(3, 3 + len(M))
        return {
            i: {j for j in range(3) if mask >> j & 1}
            for i, mask in zip(labels, M, strict=True)
        }

    left, right = lists(X), lists(Y)
    s, _ = render([(1, set(left)), (2, set(right))], left, right, sizes=(10, 11, 10))
    return s


def disjoint(k):
    for X in masks(3, k):
        if len(set(X)) == k and any(mask.bit_count() > 1 for mask in X):
            yield X


def shared(ten):
    # The common edge is at index 0 on both sides. Exchange 1 and 2.
    def swap(m):
        return (m & 1) + ((m & 2) << 1) + ((m & 4) >> 1)

    for first in (1, 3, 5, 7):
        for second in (2, 4, 6):
            if first | second != 7:
                continue
            if ten and first & second == 0:
                continue
            if (first, second) <= (swap(first), swap(second)):
                yield first, second


def cases():
    for k in (2, 3):
        for l in (1, 2):
            for a in range(l + 1):
                for b in range(k + 1):
                    if bool(a) != bool(b):
                        continue
                    if l == 2 and a == b == 0:
                        for X in disjoint(k):
                            for Y in [(1, 7), (3, 5), (3, 7)]:
                                yield ("disjoint", X, Y), exact(X, Y, False)
                    elif (k, l, a, b) == (2, 2, 1, 1):
                        for X in shared(False):
                            for Y in shared(True):
                                yield ("shared", X, Y), exact(X, Y, True)
                    else:
                        yield ("cells", k, l, a, b), coarse(k, l, a, b)


def generate():
    from generate import round_dual, solve

    certs = []
    for name, s in cases():
        for refine in (False, True):
            try:
                cert = round_dual(s, solve(s, refine=refine))
                check(s, cert)
                certs.append(cert)
                break
            except ValueError:
                continue
        else:
            raise ValueError(name)
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    for (_, s), cert in zip(cases(), certs, strict=True):
        check(s, cert)
    print(len(certs), "verified mixed pair inequalities")


def apply(s):
    """Count in each ten the events missing at most three on either side."""
    for o, v in s.views.items():
        if o == (10, 11, 10):
            high = total(
                p.r for p in v.rows(0) if p.degree()[0] >= 8 or p.degree()[1] >= 7
            )
            s.pos.append(s.one - 10 * high)


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
