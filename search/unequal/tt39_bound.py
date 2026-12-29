"""Spectral moment bounds for a pair of tens with one degree three per side."""

import gzip
import json
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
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


def system(D, t, profile):
    r, p, n = profile
    low = r is None
    s = Bank((10, 10, 11))
    O = s.one
    part = [0] if low else [0, 1]
    sizes = [1] * len(part)
    alpha = [5] if low else [2 * r, 5]
    for j, v in enumerate(n):
        if v:
            part.append(j + 2)
            sizes.append(v)
            alpha.append(2 * j - 2 if low else 2 * j - 3)
    split = profile == (None, 1, (5, 0, 4, 0)) and D == 8 and t == 1
    if split:
        part.append(part[-1])
        sizes[-1] = 2
        sizes.append(2)
        alpha.append(alpha[-1])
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
        chi = t * O if i == 0 else p * O if i == o else s.var("chi", i)
        s.pos.extend([chi, sizes[i] * O - chi])
        if split:
            s.eq.append(chi - [1, 0, 2, 0][i] * O)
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


def cases():
    for D in range(8, 46):
        for t in (0, 1):
            u = Fraction(ub(D, t), 1000)
            r = Fraction(27, 20)
            bound = (
                Fraction(161, 2)
                - 2 * t
                + 4 * D
                - 45 * r * r
                + 9 * r**4
                - (Fraction(45, 2) - 27 * r + 9 * r * r) * (u + r) ** 2
            )
            for R in profiles(D, t):
                a, _p, n = R
                m = (
                    25 - 4 * t + 8 * (n[0] + n[3])
                    if a is None
                    else 33 + 4 * a + 8 * (n[0] + n[3] + (a in (-1, 2)))
                )
                if m >= 4 * bound:
                    assert u <= 4
                    yield D, t, R, system(D, t, R)


def run(create=False):
    f = Path(__file__).with_suffix(".json.gz")
    if create:
        from generate import round_dual, solve

        certs = []
    else:
        certs = json.loads(gzip.decompress(f.read_bytes()))
    it = iter(certs)
    counts = {}
    for D, t, R, s in cases():
        if create:
            ans = solve(s)
            cert = round_dual(s, ans, 10**11)
            certs.append(cert)
        else:
            cert = next(it)
        c, v = residual(s, cert)
        if c + 100 * sum(map(abs, v.values())) >= 0:
            raise ValueError(D, t, R)
        counts[D, t] = counts.get((D, t), 0) + 1
    if len(certs) != sum(counts.values()):
        raise ValueError("extra certificates")
    print(counts)
    if create:
        f.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
