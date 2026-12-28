"""An initial singleton followed by a doubleton out of a ten.

This test uses no size constraints on either of the other contexts.
"""

import gzip
import json
import sys
from pathlib import Path

from unequal import Form, System, total

FILE = Path(__file__).with_suffix(".json.gz")


def model(n):
    a0, a1, a2, a3 = n
    assert a0 and sum(n) == 10
    # context A: x, A0,...,A3. Context B: b1,b2,other. T: q; T0,..,T3
    groups = [(0, 1, -1)] + [(0, k, i) for i, k in enumerate((a0 - 1, a1, a2, a3)) if k]
    groups += [(1, 1, 1), (1, 1, 2), (1, 0, 0)]
    c = len(groups)
    groups += [(2, 1, 3)] + [(2, 0, i) for i in range(4)]
    R = range(len(groups))
    K = range(3)
    d = [x for x, y, z in groups]
    by = [[i for i in R if d[i] == a] for a in K]

    # A size of 0 denotes an unknown group size, possibly empty.
    def edge(i, j):
        """True for complete, False for empty, None for unspecified."""
        i, j = sorted((i, j))
        t, _, k = groups[j]
        h, _, m = groups[i]
        if h == t:
            return False
        if not i:
            return k == 0 if t == 1 else j == c
        if h == 0:
            if t == 1:
                return bool(m & k) if k else None
            if j == c:
                return not m
            return False if m & k else None
        if j == c:
            return bool(m)
        if m:
            return bool(m & k)
        return None

    s = System()

    def p(i):
        return s.var("p", i)

    def bare(i, j):
        if i == j:
            return p(i)
        if edge(i, j) is False:
            return Form()
        return s.var("u", *sorted((i, j)))

    def gram(x, y):
        if x is None:
            return s.one if y is None else p(y[0])
        if y is None:
            return p(x[0])
        i, h = x
        j, k = y
        if h == k:
            if h == d[i] or h == d[j]:
                return bare(i, j)
            if edge(i, j):
                return Form()
        elif d[i] == h:
            return gram((i, k), y)
        elif d[j] == k:
            return gram(x, (j, h))
        elif i == j and groups[i][1] == 1:
            return Form()
        return s.var("G", *sorted((x, y)))

    # Only the A groups need both opposite projections.
    L = [None] + [(i, h) for i in R for h in (K if d[i] == 0 else [d[i]])]
    s.blocks.append([[gram(x, y) for x in L] for y in L])
    for h in K:
        for x in L:
            s.eq.append(gram(x, None) - total(gram(x, (j, h)) for j in by[h]))
    for i in R:
        if groups[i][1]:
            s.pos.append(groups[i][1] * s.one - 9 * p(i))
    for mask in range(1, 1 << len(by[0])):
        H = [i for i in by[0] if mask >> i & 1]
        z = sum(groups[i][1] for i in H)
        if z > 1:
            val = total(gram((i, 1), (j, 2)) for i in H for j in H)
            s.pos.append((z - 1) * total(p(i) for i in H) - 8 * val)
    # P_T f_x is a multiple of f_q. Use the mask to choose a vector
    # orthogonal to that whole line.
    for i in by[0][1:]:
        s.eq.append(gram((0, 2), (i, 0 if groups[i][2] else 1)))
    s.pos.append(40 * p(0) - s.one)
    return s


def cases():
    for a0 in range(1, 11):
        for a1 in range(11 - a0):
            for a2 in range(a1, 11 - a0 - a1):
                a3 = 10 - a0 - a1 - a2
                if a1 + a3 == 0:
                    continue
                yield a0, a1, a2, a3


def check(s, cert):
    from verify import residual

    c, r = residual(s, cert)
    if c + sum(map(abs, r.values())) >= 0:
        raise ValueError("unverified")


def generate():
    from generate import round_dual, solve

    certs = []
    for n in cases():
        s = model(n)
        cert = round_dual(s, solve(s))
        check(s, cert)
        certs.append(cert)
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    for n, cert in zip(cases(), certs, strict=True):
        check(model(n), cert)
    print(len(certs), "verified leaf inequalities")


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
