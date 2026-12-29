"""Spectral moment bounds for a pair of tens with one degree three per side."""

import gzip
import json
import sys
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path

from unequal import Bank, total
from verify import residual


def ub(D, t):
    # Upper bound in thousandths
    z = isqrt(900000000000 * (18 - 2 * t + 4 * D))
    return isqrt(2500000 + z) + 1


def profiles(D, t):
    for a in range(min(D, 9) + 1):
        for b in range(min(D, 9) - a + 1):
            d = a + b
            for r in (-1, 0, 1, 2):
                if r in [-1, 2] and (a if r == -1 else b) == 0:
                    continue
                for p in (0, 1):
                    if r == -1 and t and p:
                        continue
                    if r == 2 and p != t:
                        continue
                    n = [a, 6 - 2 * a + b + p, 3 + a - 2 * b - p, b]
                    n[r + 1] -= 1
                    if min(n) < 0 or 3 * d + r - 8 > D:
                        continue
                    yield r, p, tuple(n)
    for a in range(min(7, D + 1)):
        for c in range(2):
            b = a - 2 * c - t
            n = [a, 9 - a - b - c, b, c]
            if min(n) < 0 or a + c > D:
                continue
            yield None, t, tuple(n)


def system(D, t, profile, counts, ref=None):
    r, p, n = profile
    low = r is None
    s = Bank((10, 10, 11))
    O = s.one
    part = [0] if low else [0, 1]
    sizes = [1] * len(part)
    alpha = [5] if low else [2 * r, 5]
    for j, v in enumerate(n):
        v -= counts[j]
        if counts[j]:
            part.append(j + 2)
            sizes.append(counts[j])
            alpha.append(2 * j - (2 if low else 3))
        if v:
            part.append(j + 2)
            sizes.append(v)
            alpha.append(2 * j - 2 if low else 2 * j - 3)
    chc = (
        [t]
        + ([] if low else [p])
        + [
            z
            for j in range(4)
            for z in (
                ([counts[j]] if counts[j] else []) + ([0] if n[j] > counts[j] else [])
            )
        ]
    )
    if ref:
        free = [i for i in range(1 + int(not low), len(sizes)) if not chc[i]]
        z, w = ref
        sizes2 = []
        alpha2 = []
        chc2 = []
        beta = []
        for i, k in enumerate(sizes):
            if i in free:
                j = free.index(i)
                for n0, R0 in [(z[j], -1), (w[j], 1), (k - z[j] - w[j], 0)]:
                    if n0:
                        sizes2.append(n0)
                        alpha2.append(alpha[i])
                        chc2.append(0)
                        beta.append(R0)
            else:
                sizes2.append(k)
                alpha2.append(alpha[i])
                chc2.append(chc[i])
                beta.append(None)
        sizes = sizes2
        alpha = alpha2
        chc = chc2
        part = sizes
        for i, b in enumerate(beta):
            if b is not None:
                s.eq.append(16 * s.var("y", 2, 0, i) - sizes[i] * b * O)
        s.sizes = sizes
    assert len(chc) == len(sizes)
    assert sum(chc) == 3
    o = 0 if low else 1
    G = range(len(part))

    def val(l, i, j):
        return s.var("y", l, min(i, j), max(i, j))

    def tr(l, i):
        return s.var("tr", l, i) if sizes[i] > 1 else val(l, i, i)

    def block(idx, fun):
        nodes = [(q, i) for q in range(3) for i in idx]
        s.blocks.append([[fun(q + u, i, j) for q, i in nodes] for u, j in nodes])
        X = nodes[: 2 * len(idx)]
        s.blocks.append(
            [
                [
                    ub(D, t) * fun(q + u + 1, i, j) - 4000 * fun(q + u + 2, i, j)
                    for q, i in X
                ]
                for u, j in X
            ]
        )

    block(G, val)
    for i in G:
        if sizes[i] > 1:
            block([i], lambda l, a, b, i=i: sizes[i] * tr(l, i) - val(l, i, i))
        s.eq.append(tr(0, i) - sizes[i] * O)
        s.eq.append(32 * tr(2, i) - 5 * sizes[i] * O)
        for j in G:
            if j >= i:
                s.eq.append(val(0, i, j) - (sizes[i] if i == j else 0) * O)
        for l in range(3):
            s.eq.append(
                32 * val(l + 2, o, i) - total(alpha[j] * val(l, j, i) for j in G)
            )
        chi = chc[i] * O
        for l in (1, 2):
            s.eq.append(
                32 * total(val(l + 2, i, j) for j in G)
                - total(
                    (3 + 2 * (j == 0) - 2 * int(chc[j] > 0)) * val(l, i, j) for j in G
                )
            )
        if i and chc[i]:
            s.pos.append(16 * val(2, i, 0))
        s.pos.extend([chi, sizes[i] * O - chi])
        s.eq.append(
            32 * total(val(2, i, j) for j in G)
            - (3 * sizes[i] + 2 * (i == 0)) * O
            + 2 * chi
        )
    s.eq.append(512 * total(val(4, i, j) for i in G for j in G) - (41 - 4 * t) * O)
    s.eq.append(512 * total(tr(4, i) for i in G) - (161 - 4 * t + 8 * D) * O)
    s.pos.append(8 * total(tr(1, i) for i in G if i != o) - 27 * O)

    def ex(i, j):
        return s.var("e", min(i, j), max(i, j))

    for i, j in combinations_with_replacement(G, 2):
        if i == j == 0:
            continue
        cap = sizes[i] * (sizes[j] - (i == j))
        z = ex(i, j)
        s.pos.extend([z, cap * O - z])
        if i == o or j == o:
            a = j if i == o else i
            h = alpha[a]
            s.eq.append(
                z
                - (cap if h in ((-2, 4) if (i == 0 or j == 0) else (-3, 3)) else 0) * O
            )
        if i == 0:
            R = 16 * val(2, i, j)
            s.pos.extend([z + R, cap * O + z - R])
        else:
            v = 32 * val(2, i, j) - (5 * sizes[i] if i == j else 0) * O
            s.pos.extend([cap * O + 2 * z - v, cap * O + 2 * z + v])

    for i in G:
        d = total(ex(i, j) for j in G if (i, j) != (0, 0))
        if i:
            s.eq.append(1024 * tr(4, i) - 33 * sizes[i] * O - 8 * d - 64 * val(2, i, 0))
        else:
            s.eq.append(1024 * tr(4, i) - (25 - 4 * t) * O - 8 * d)
    s.dedup()
    return s


def centered(D, t, R, counts, ref=None):
    s = system(D, t, R, counts, ref)
    O = s.one
    r, p, n = R
    o = int(r is not None)
    sizes = [1] * (o + 1) + [
        z for j in range(4) for z in [counts[j], n[j] - counts[j]] if z
    ]
    sizes = s.sizes if ref else sizes
    g = range(len(sizes))
    sets = [g, [0]]

    def y(l, i, j):
        return s.var("y", l, min(i, j), max(i, j))

    def m(l, i, j):
        return total(y(l, a, b) for a in sets[i] for b in sets[j])

    z = [
        8 * total(y(1, i, m) for i in g if i != o for m in sets[k]) - u * O
        for k, u in enumerate([18 + 2 * o, 3 + 2 * p])
    ]

    def diag(i):
        return y(1, i, i) if sizes[i] == 1 else s.var("tr", 1, i)

    raw = 8 * total(diag(i) for i in g if i != o) - 27 * O
    k = s.pos.index(raw)
    A = 8 * m(1, 0, 0) - 22 * O
    B = 8 * m(1, 0, 1) - 4 * O
    C = 8 * m(1, 1, 1) - (1 - 2 * t) * O
    e = 16 * m(3, 0, 0) - m(1, 0, 0) - 2 * m(1, 0, 1) - m(1, 1, 1)
    v = 9 * 333**2 * s.pos[k] + 41100 * e - 666 * (227 * z[0] + 14 * z[1])
    for a, b in [(227, 14), (282, 110)]:
        v.add(A, a * a).add(B, 2 * a * b).add(C, b * b)
    s.pos[k] = v
    return s


def expand(R):
    r, p, n = R
    for c in product(*(range(1 + x) for x in n)):
        if sum(c) != 2 - int(r is not None) * p:
            continue
        if c[0] and (r is None or p):
            continue
        if r is None and (n[3] != c[3]):
            continue
        yield c


def split(R, c, ce):
    r, p, n = R
    o = int(r is not None)
    s = centered(7, 1, R, c)
    chc = (
        [1]
        + ([p] if o else [])
        + [
            z
            for j in range(4)
            for z in (([c[j]] if c[j] else []) + ([0] if n[j] > c[j] else []))
        ]
    )
    chi = [i for i in range(1, len(chc)) if chc[i]]
    a, b, h = ce

    def y(i, j):
        return 16 * s.var("y", 2, min(i, j), max(i, j))

    s.eq.append(total(y(0, i) for i in chi) - (a + b) * s.one)
    s.eq.append(total(2 * y(i, j) for i in chi for j in chi) - (4 + 4 * h) * s.one)
    for i in chi:
        s.eq.append(
            s.var("e", 0, i)
            - (2 in (a, b) and (chc[i] == 2 or (a if i == chi[0] else b) == 2)) * s.one
        )
        if chc[i] == 1:
            s.eq.append(y(0, i) - (a if i == chi[0] else b) * s.one)
    return s


def dx(R, c, ce, h):
    a, b, _ = ce
    s = split(R, c, ce)
    s.eq.append(1024 * s.var("y", 4, 0, 0) - (21 + 8 * (h + a + b)) * s.one)
    return s


def rem(R, c, ce, h):
    a, b, _ = ce
    r, p, n = R
    o = int(r is not None)
    chc = (
        [1]
        + ([p] if o else [])
        + [
            z
            for j in range(4)
            for z in (([c[j]] if c[j] else []) + ([0] if n[j] > c[j] else []))
        ]
    )
    sizes = [1] * (o + 1) + [z for j in range(4) for z in [c[j], n[j] - c[j]] if z]
    free = [i for i in range(1 + o, len(sizes)) if not chc[i]]
    for z in product(*(range(v + 1) for v in [sizes[i] for i in free])):
        if sum(z) != a + b + h - int(r == -1):
            continue
        for w in product(*(range(sizes[i] - v + 1) for i, v in zip(free, z))):
            if sum(w) != h - 1 - int(r == 1 and not p):
                continue
            s = dx(R, c, ce, h)
            for i, zz, ww in zip(free, z, w):
                s.eq.append(16 * s.var("y", 2, 0, i) - (ww - zz) * s.one)
                s.eq.append(s.var("e", 0, i) - zz * s.one)
            yield z, w, s


def run(create=False):
    f = Path(__file__).with_suffix(".json.gz")
    if create:
        from generate import round_dual, solve

        certs = []
    else:
        certs = json.loads(gzip.decompress(f.read_bytes()))
    it = iter(certs)
    count = [0] * 5

    def check(k, s):
        if create:
            q = solve(s)
            cert = None
            if q.z[0] < -1e-8:
                cert = round_dual(s, q, 10**11)
                a, b = residual(s, cert)
                if a + 100 * sum(map(abs, b.values())) >= 0:
                    cert = None
            certs.append(cert)
        else:
            cert = next(it)
        if cert is None:
            return False
        a, b = residual(s, cert)
        if a + 100 * sum(map(abs, b.values())) >= 0:
            raise ValueError("certificate")
        count[k] += 1
        return True

    for R in profiles(7, 1):
        for c in expand(R):
            if check(0, centered(7, 1, R, c)):
                continue
            for ce in product(range(3), range(3), range(1, 4)):
                if ce[:2] == (2, 2):
                    continue
                if check(1, split(R, c, ce)):
                    continue
                for h in range(1, 4):
                    if check(2, dx(R, c, ce, h)):
                        continue
                    if sum(ce[:2]) + h > 3:
                        raise ValueError("low inclusion")
                    if R[0] is None or R[0] == 2:
                        raise ValueError("omitted")
                    for z, w, s in rem(R, c, ce, h):
                        if check(3, s):
                            continue
                        if not check(4, centered(7, 1, R, c, (z, w))):
                            raise ValueError((R, c, ce, h, z, w))
    if not create and any(True for _ in it):
        raise ValueError("extra")
    if create:
        f.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )
    print(count, sum(count))


if __name__ == "__main__":
    run("--generate" in sys.argv)
