"""A ten has at most three rows of degree six or more towards another ten."""

import gzip
import json
import sys
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

from mixed_high import check
from pair_five import partition
from unequal import Form, System, total

FILE = Path(__file__).with_suffix(".json.gz")


def triples():
    for i, j, k in combinations_with_replacement([3, 4], 3):
        for h in range(5):
            counts = [
                0,
                6 - i - j + h,
                6 - i - k + h,
                i - h,
                6 - j - k + h,
                j - h,
                k - h,
                h,
            ]
            counts[0] = 10 - sum(counts)
            if min(counts) >= 0:
                yield i, j, k, h, tuple(counts)


def quads():
    perm = [
        tuple(sum(1 << j for i, j in enumerate(P) if k >> i & 1) for k in range(16))
        for P in permutations(range(4))
    ]
    found = set()
    for *_, C in triples():
        for u in product(*[range(i + 1) for i in C]):
            if sum(u) != 6:
                continue
            if any(
                sum(q for i, q in enumerate(u) if i >> j & 1) not in [3, 4]
                for j in range(3)
            ):
                continue
            L = tuple(c - v for c, v in zip(C, u)) + u
            found.add(min(tuple(L[j] for j in g) for g in perm))
    return sorted(found)


def model(C):
    """Projection triples. A None count means an unrestricted cell, possibly empty."""
    a = len(C).bit_length() - 1
    s = System()
    X = range(a)
    k = [(m, r) for m, r in enumerate(C) if r != 0]
    Y = range(a, a + len(k))
    G = range(a + len(k))
    n = [1] * a + [r for m, r in k]
    masks = [1 << i for i in X] + [m for m, r in k]

    def p(i):
        return s.var("p", i)

    def g(x, y):
        if x is None:
            return s.one if y is None else p(y[0])
        if y is None:
            return p(x[0])
        (i, u), (j, v) = sorted((x, y))
        same = (i < a) == (j < a)
        edge = not same and masks[i] & masks[j]
        if u == v == 0:
            if i == j:
                return p(i)
            if not edge:
                return Form()
        elif u == 2 and v in [0, 2] or u == 0 and v == 2:
            if edge:
                return Form()
            u = v = 2
        elif (u == 1 and v == 0) or (u == 0 and v == 1):
            if same:
                u = v = 1
            else:
                return g((i, 0), (j, 0))
        elif i == j and n[i] == 1 and u != v:
            return Form()
        return s.var("g", (i, u), (j, v))

    L = [None] + [(i, u) for i in G for u in range(3)]
    s.blocks.append([[g(x, y) for y in L] for x in L])
    for i in G:
        if n[i] is not None:
            s.pos.append(n[i] * s.one - 9 * p(i))
    for u in range(3):
        for x in L:
            s.eq.append(g(x, None) - total(g(x, (i, u)) for i in Y))
    for i in Y:
        if n[i] is not None and n[i] > 1:
            s.pos.append((n[i] - 1) * p(i) - 8 * g((i, 1), (i, 2)))
    mass = total(p(i) for i in X)
    s.pos.append((10 - a) * s.one - 9 * (s.one - mass))
    s.pos.append(
        (9 - a) * (s.one - mass)
        - 8 * (s.one - 2 * mass + total(g((i, 1), (j, 2)) for i in X for j in X))
    )
    return s


def cases():
    s = partition((1, 1, 8), (0, 4, 4, 2), (None,) * 4)
    s.pos.append(200 * (s.var("p", 0) + s.var("p", 1)) - 31 * s.one)
    yield "pair", s
    for C in quads():
        yield "".join(map(str, C)), model(C)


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
        certs = json.load(f)
    count = len(certs)
    for name, s in cases():
        check(s, certs.pop(name))
    if certs:
        raise ValueError("unexpected certificate")
    print(count, "verified pair and four-row exclusions")


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
