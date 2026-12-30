"""Check the restricted path counterexamples on symmetric parity graphs.

Pure Python. Run with the certificate files in the same directory.
Only I, individual vertices and the unused projections of full bases
are tested as endpoints. Arbitrary proper-clique complements are not tested.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement as repeats
from math import comb
from pathlib import Path
import json


def ways(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def pair(a, c, i, s):
    return min(a, c), max(a, c), i, s


def union(p):
    return p[0] + p[1] - p[2]


def key(*xs):
    return tuple(sorted(xs))


def omega(n, b, d, j, h):
    # Fixed-intersection average on degree-h subset harmonics.
    return sum(
        (-1) ** (h - i)
        * comb(h, i)
        * F(ways(j, i), comb(b, i))
        * F(ways(d - j, h - i), comb(n - b, h - i))
        for i in range(h + 1)
    )


def rank_psd(M):
    # Rational symmetric elimination. A zero diagonal forces a zero row.
    G = [row.copy() for row in M]
    n = len(G)
    assert all(G[i][j] == G[j][i] for i in range(n) for j in range(i))
    rank = 0
    for i in range(n):
        piv = G[i][i]
        assert piv >= 0
        if not piv:
            assert not any(G[i][i:])
        else:
            rank += 1
            for j in range(i + 1, n):
                for k in range(i + 1, n):
                    G[j][k] -= G[j][i] * G[i][k] / piv
    return rank


def check(filename, m, clones):
    src = json.loads(Path(__file__).with_name(filename).read_text())
    sizes = (1, 3, 5)
    assert src["m"] == m and tuple(src["L"]) == sizes
    assert isinstance(src["den"], int) and src["den"] > 0
    assert all(isinstance(v, int) for v in src["data"])
    pairs = [
        pair(a, c, i, s)
        for a, c in repeats(sizes, 2)
        for i in range(max(0, a + c - m), min(a, c) + 1)
        for s in (0, 1)
    ]
    keys = [k for l in (1, 2, 3) for k in repeats(sizes, l) if sum(k) <= m]
    keys += [(p, q) for p, q in repeats(pairs, 2) if union(p) + union(q) <= m]
    assert len(keys) == len(set(keys)) == len(src["data"])
    v = dict(zip(keys, [F(a, src["den"]) for a in src["data"]]))

    # r(a_1,...,a_l) is an orbit sum with actual cover labels fixed.
    def r(*a):
        return v.get(key(*a), F(0))

    def u(p, b, d, j, t):
        return v.get(key(p, pair(b, d, j, t)), F(0))

    D = sum(comb(m, b) * k for b, k in zip(sizes, clones))
    assert m % 2 == 1 and m >= 4
    for b, k in zip(sizes, clones):
        assert r(b) == F(comb(m, b) * k, D) > 0
    assert all(r(a, b) >= 0 for a, b in repeats(sizes, 2))

    # Basis sums for words through three letters.
    for l in range(3):
        for a in repeats(sizes, l):
            g = r(*a) if l else F(1)
            assert sum(r(*a, b) for b in sizes) == g
            assert (4 - l) * sum(b * r(*a, b) for b in sizes) == (m - sum(a)) * g

    path_count = 0
    for p in pairs:
        a, c, i, s = p
        n = m - union(p)
        rows = 2 + s
        # Insert a fourth letter in the open path X-B-Z.
        for b in sizes:
            if b > n:
                continue
            g = (
                r(a, b, c)
                if not s and not i
                else r(a, b) if s and a == c == i else F(0)
            )
            choices = [
                (d, j) for d in sizes for j in range(max(0, b + d - n), min(b, d) + 1)
            ]
            for t in (0, 1):
                assert sum(u(p, b, d, j, t) for d, j in choices) == g

            def both(d, j):
                return u(p, b, d, j, 1) + (rows - 1) * u(p, b, d, j, 0)

            assert sum(j * both(d, j) for d, j in choices) == b * g
            assert sum(d * both(d, j) for d, j in choices) == n * g

        # Each fixed-endpoint Gram splits over subset degree h and
        # the two eigenspaces of J-I on the remaining row indices.
        for h in range(min(max(sizes), n // 2) + 1):
            levels = [b for b in sizes if h <= b <= n - h]
            if not levels:
                continue
            for sig in (-1, rows - 1):
                G = []
                for b in levels:
                    row = []
                    for d in levels:
                        z = sum(
                            omega(n, b, d, j, h)
                            * (u(p, b, d, j, 1) + sig * u(p, b, d, j, 0))
                            for j in range(max(0, b + d - n), min(b, d) + 1)
                        )
                        row.append(z * F(comb(n - 2 * h, b - h), comb(n, b)))
                    G.append(row)
                rank_psd(G)
                path_count += 1

    # Nullity of the one-letter Gram on aggregate vertices. The only
    # relations are the m+3 differences of the four cover and m label rows.
    nullity = 0
    for h in range(max(sizes) + 1):
        levels = [b for b in sizes if h <= b <= m - h]
        for sig in (-1, 3):
            G = []
            for b in levels:
                row = []
                for d in levels:
                    z = r(b) if b == d else F(0)
                    z += sig * omega(m, b, d, 0, h) * r(b, d)
                    row.append(z * F(comb(m - 2 * h, b - h), comb(m, b)))
                G.append(row)
            nullity += (
                (len(G) - rank_psd(G))
                * (3 if sig == -1 else 1)
                * (comb(m, h) - ways(m, h - 1))
            )
    assert nullity == m + 3
    print(
        f"m={m}, d={D}, {len(keys)} orbit moments, {path_count} path blocks, "
        f"aggregate nullity {nullity}. Restricted test passes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check("cert11_69.json", 11, (69, 7, 1))
    check("cert13_55.json", 13, (55, 9, 1))
