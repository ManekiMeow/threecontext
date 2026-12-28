"""A ten-event intermediate context bounds the mass at a two-step start.

See MIXED_HIGH.md. Certificate verification uses only the standard library.
"""

import gzip
import json
import sys
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, permutations
from pathlib import Path

from pair_five import partition
from unequal import Form, System, total

FILE = Path(__file__).with_suffix(".json.gz")
# Probability ceilings by the size of the two-step neighbourhood.
CAPS = {1: (1, 120), 2: (59, 2000), 3: (1, 16), 4: (11, 125), 5: (132, 1250)}


@cache
def masks(m, k):
    """Unordered full lists on m columns, including repeated lists."""
    full = (1 << m) - 1
    perms = [
        tuple(
            sum(((row >> i) & 1) << j for j, i in enumerate(p))
            for row in range(full + 1)
        )
        for p in permutations(range(m))
    ]
    result = []
    for Y in combinations_with_replacement(range(1, full + 1), k):
        if any(not any(y & (1 << j) for y in Y) for j in range(m)):
            continue
        if all(Y <= tuple(sorted(t[y] for y in Y)) for t in perms):
            result.append(Y)
    return result


def marked(m, Y):
    """Three projections of each marked event. The middle side is a ten."""
    k = len(Y)
    # x, its k neighbours in the ten, and all m two-step endpoints.
    d = [0] + [1] * k + [2] * m
    R = range(len(d))
    middle = range(1, k + 1)
    target = range(k + 1, len(d))
    s = System()

    def p(i):
        return s.var("p", i)

    def edge(i, j):
        i, j = sorted((i, j))
        if i == 0:
            return 1 <= j <= k
        return d[i] == 1 and d[j] == 2 and bool(Y[i - 1] & (1 << (j - k - 1)))

    def bare(i, j):
        if i == j:
            return p(i)
        if not edge(i, j):
            return Form()
        return s.var("u", *sorted((i, j)))

    def gram(x, y):
        if x is None:
            return s.one if y is None else p(y[0])
        if y is None:
            return p(x[0])
        i, h = x
        j, l = y
        if h == l:
            if d[i] == h or d[j] == h:
                return bare(i, j)
            if edge(i, j):
                return Form()
        elif d[i] == h:
            return gram((i, l), y)
        elif d[j] == l:
            return gram(x, (j, h))
        elif i == j:
            return Form()
        return s.var("G", *sorted((x, y)))

    L = [None] + [(i, h) for i in R for h in range(3)]
    s.blocks.append([[gram(x, y) for x in L] for y in L])
    s.eq.append(p(0) - total(bare(0, j) for j in middle))
    for i in middle:
        s.eq.append(p(i) - total(bare(i, j) for j in target))
    for i in R:
        s.pos.append(s.one - 9 * p(i))
    # P_middle f_x has no support on columns outside the two-step set.
    s.eq.append(p(0) - total(gram((0, 1), (j, 2)) for j in target))
    y = total(p(i) for i in middle)
    h = total(gram((i, 0), (j, 2)) for i in middle for j in middle)
    s.pos.append((10 - k) * s.one - 9 * (s.one - y))
    s.pos.append((1 - k) * (s.one - y) + 8 * y - 8 * h)
    return s, p(0), y


def grouped(m, k):
    s = partition((1, None), (m, None), (10 - k, k))
    return s, s.var("p", 0), s.var("p", 5)


def cases():
    for m in range(1, 7):
        for k in range(1, max(1, m - 1) + 1):
            exact = (m, k) in {(3, 2), (4, 2), (4, 3)}
            for Y in masks(m, k) if exact else [()]:
                tag = f"{m}-{k}-" + ",".join(map(str, Y))

                def build(m=m, k=k, Y=Y):
                    return marked(m, Y) if Y else grouped(m, k)

                if (m, k) != (4, 2):
                    s, x, y = build()
                    s.pos.append(18 * x + 6 * y - max(1, m - 1) * s.one)
                    yield "charge-" + tag, s
                if m <= 5:
                    if m == 4 and k == 1:
                        continue  # singleton bound
                    num, den = CAPS[m]
                    if (m, k) == (3, 1):
                        num, den = 191, 5000
                    elif (m, k) == (3, 2) and Y in [(1, 7), (3, 7), (7, 7)]:
                        num, den = 13, 250
                    elif (m, k) == (5, 4):
                        num, den = 1013, 10000
                    s, x, _ = build()
                    s.pos.append(den * x - num * s.one)
                    yield "cap-" + tag, s
            if (m, k) == (4, 2):
                s, x, y = grouped(m, k)
                s.pos.append(18 * x + 6 * y - 3 * s.one)
                yield "charge-4-2", s


def check(s, cert):
    from verify import residual

    constant, row = residual(s, cert)
    if constant + 10 * sum(map(abs, row.values())) >= 0:
        raise ValueError("unverified")


def generate():
    from generate import round_dual, solve

    certs = {}
    for name, s in cases():
        cert = round_dual(s, solve(s))
        check(s, cert)
        certs[name] = cert
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    size = len(certs)
    for name, s in cases():
        check(s, certs.pop(name))
    if certs:
        raise ValueError("extra certificates")
    print(size, "verified two-step inequalities")


@cache
def cap(targets, d):
    """Additional cap on 10 p. Works on arbitrary triangle-free extensions."""
    bound = Fraction(10, 9)
    for (n, t), (h, k) in ((targets, d), (targets[::-1], d[::-1])):
        m = n - h
        if t != 10 or m not in CAPS:
            continue
        num, den = CAPS[m]
        if (m, k) == (3, 1):
            num, den = 191, 5000
        if (m, k) == (5, 4):
            num, den = 1013, 10000
        bound = min(bound, Fraction(10 * num, den))
    return bound


def allowed(o, dest, n):
    """A pair in a ten misses at least seven columns in total opposite a ten."""
    if dest or o[0] != 10:
        return True
    for target, middle in ((1, 2), (2, 1)):
        a, b, c = n[target]
        if o[middle] == 10 and a + b + 2 * c > 2 * o[target] - 7:
            return False
    return True


def apply(s):
    """Charge each high root and enforce the two-ten count after averaging."""
    for o, v in s.views.items():
        a, b, c = o
        for p in v.pairs.values():
            d = p.degree()
            for target, middle in ((1, 2), (2, 1)):
                m = o[target] - d[target - 1]
                if o[middle] != 10 or m > 6:
                    continue
                y = p.inner([0], p.neighbours(middle))
                s.pos.append(5 * max(1, m - 1) * p.r - 9 * p.g[1][1] - 3 * y)
        if a == c == 10:
            s.pos.append(
                s.one - a * total(p.r for p in v.rows(0) if b - p.degree()[0] <= 3)
            )
        if a == 11 and b == c == 10:
            s.pos.append(
                2 * s.one - a * total(p.r for p in v.rows(0) if max(p.degree()) >= 8)
            )


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
