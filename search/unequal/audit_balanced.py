"""Fresh expansion in commuting scalar monomials, unordered term comparison and rational LDL."""

import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations

from six_balanced import FILE, matrices, profiles


def f(a):
    return {a: 1}


def sub(*vectors):
    out = {0: 1}
    for v in vectors:
        for i, k in v.items():
            out[i] = out.get(i, 0) - k
    return out


def form(*terms):
    out = Counter()
    for c, u, v in terms:
        for i, s in u.items():
            for j, t in v.items():
                out[min(i, j), max(i, j)] += c * s * t
    return tuple(sorted((i, j, c) for (i, j), c in out.items() if c))


def gram(size, eq):
    out = []
    for a in eq:
        assert len(a) == size * size and all(type(z) == int for z in a)
        rep = []
        for i in range(size):
            for j in range(i, size):
                c = a[i * size + j]
                assert c == a[j * size + i]
                if i == j:
                    assert c % 2 == 0
                    c //= 2
                if c:
                    rep.append((i, j, c))
        out.append(tuple(rep))
    return out


def make(key):
    marks = {4: 3, 8: 4}[len(key)]
    Q = [(m, int(n)) for m, n in enumerate(key) if int(n)]
    B = [(None, 4), *Q]
    assert sum(m for _, m in B) == 10
    labels = iter(range(1, 1 + 3 * (marks + len(B))))
    X = [tuple(f(next(labels)) for _ in range(3)) for i in range(marks)]
    Y = [tuple(f(next(labels)) for _ in range(3)) for i in B]
    psi = f(0)
    eq = []
    pos = []

    def zero(u, v):
        eq.append(form((1, u, v)))

    def same(u, v, x, y):
        eq.append(form((1, u, v), (-1, x, y)))

    def cell(F, U, V, m, rest=False):
        if not rest:
            pos.append(form((1, F, psi)))
        pos.append(form((m, psi, psi), (-9, F, psi)))
        if m == 1:
            zero(U, V)
        else:
            pos.append(form((m - 1, F, psi), (-8, U, V)))

    for i in range(3):
        v = sub(*(g[i] for g in Y))
        zero(v, v)
    for T, sizes in [(X, [1] * marks), (Y, [m for _, m in B])]:
        for (u, p, q), n in zip(T, sizes):
            same(u, u, u, psi)
            same(p, psi, u, psi)
            same(q, psi, u, psi)
            cell(u, p, q, n)
            for x, r, s in T:
                same(p, r, u, r)
                same(q, s, u, s)
        for t1, t2 in combinations(T, 2):
            zero(t1[0], t2[0])
    rest = [sub(*(g[i] for g in X)) for i in range(3)]
    cell(*rest, 10 - marks, True)
    for (m, n), (y, v, w) in zip(B, Y):
        for i, (x, p, q) in enumerate(X):
            same(x, y, x, v)
            same(x, y, p, y)
            same(q, w, q, y)
            same(q, w, x, w)
            sees = m is not None and (i == 0 or bool(m & (1 << (i - 1))))
            if sees:
                zero(q, y)
            else:
                zero(x, y)
    if key == "01111110":
        pos.append(form((-7, psi, psi), *((20, x[0], psi) for x in X)))
    return eq, pos


def ldl(G):
    n = len(G)
    L = [[0] * n for _ in range(n)]
    d = []
    for i in range(n):
        diag = G[i][i] - sum(L[i][k] ** 2 * d[k] for k in range(i))
        assert diag > 0
        d.append(diag)
        for j in range(i + 1, n):
            L[j][i] = Fraction(
                G[j][i] - sum(L[i][k] * L[j][k] * d[k] for k in range(i)), diag
            )
    assert all(L[i][j] == 0 for i in range(n) for j in range(i, n))


def independent():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    counts = Counter()
    dims = Counter()
    terms = 0
    for key, cert in data.items():
        n = tuple(map(int, key))
        if len(n) == 8:
            deg = [sum(m for s, m in enumerate(n) if (s >> i) & 1) for i in range(3)]
            counts[tuple(deg)] += 1
        size, eq, pos = matrices(n)
        dims[size] += 1
        terms += len(eq) + len(pos)
        a, b = make(key)
        eq, pos = gram(size, eq), gram(size, pos)
        assert Counter(a) == Counter(eq)
        assert Counter(b) == Counter(pos)
        assert all(type(u) == int for u in cert)
        assert all(u <= 0 for u in cert[len(eq) :])
        out = [[0] * size for _ in range(size)]
        for v, r in zip(cert, eq + pos, strict=True):
            for i, j, c in r:
                out[i][j] += v * c
                out[j][i] += v * c
        ldl(out)
    assert counts == {(5, 3, 3): 2, (4, 4, 3): 2, (4, 3, 3): 7, (3, 3, 3): 6}
    assert sorted(k for k in data if len(k) == 4) == ["0114", "0213", "1113"]
    assert len(set(profiles())) == 20
    print(len(data), terms, counts, dims)


if __name__ == "__main__":
    independent()
