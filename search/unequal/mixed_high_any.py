"""A ten has at most three rows missing at most four, for any target size."""

import gzip
import json
import sys
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

from mixed_high import check
from mixed_high_six import model
from pair_five import partition

FILE = Path(__file__).with_suffix(".json.gz")


def ct(allowed):
    for i, j, k in combinations_with_replacement(allowed, 3):
        for h in range(8):
            counts = [
                0,
                9 - i - j + h,
                9 - i - k + h,
                i - h,
                9 - j - k + h,
                j - h,
                k - h,
                h,
            ]
            counts[0] = 13 - sum(counts)
            if min(counts) >= 0:
                yield i, j, k, h, tuple(counts)


def cq(allowed=(6, 7)):
    perm = [
        tuple(sum(1 << j for i, j in enumerate(P) if k >> i & 1) for k in range(16))
        for P in permutations(range(4))
    ]
    found = set()
    for *_, C in ct(allowed):
        for u in product(*[range(i + 1) for i in C]):
            if sum(u) != 9:
                continue
            if any(
                sum(q for i, q in enumerate(u) if i >> j & 1) not in allowed
                for j in range(3)
            ):
                continue
            if any(
                sum(q for i, q in enumerate(u) if i & j == j) > 7 for j in (3, 5, 6)
            ):
                continue
            if u[7] > 6:
                continue
            L = tuple(c - v for c, v in zip(C, u)) + u
            found.add(min(tuple(L[j] for j in g) for g in perm))
    return sorted(found)


def cases():
    # m,n are numbers of misses in an arbitrary target, t is their intersection.
    for m in range(2, 5):
        for n in range(m, 5):
            for t in range(m + n - 4):
                counts = (t, n - t, m - t, None)
                if (m, n, t) == (4, 4, 0):
                    s = partition((1, 1, 8), counts, (None,) * 4)
                else:
                    s = model(counts)
                cap = 177 if m == n == 4 and t in (1, 2) else 155
                s.pos.append(1000 * (s.var("p", 0) + s.var("p", 1)) - cap * s.one)
                yield f"pair-{m}{n}{t}", s
    for C in cq():
        yield "".join(map(str, C[:15])), model(C[:15] + (None,))


def generate():
    from generate import round_dual, solve

    certs = {}
    for name, s in cases():
        for refine in (False, True):
            try:
                cert = round_dual(s, solve(s, refine=refine))
                check(s, cert)
                certs[name] = cert
                break
            except ValueError:
                pass
        else:
            raise ValueError(name)
    FILE.write_bytes(
        gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
    )


def verify():
    with gzip.open(FILE) as f:
        d = json.load(f)
    count = len(d)
    for name, s in cases():
        check(s, d.pop(name))
    if d:
        raise ValueError("unexpected certificate")
    print(count, "verified pair bounds and four-row exclusions")


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
