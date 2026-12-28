"""Restrictions on two vertex-disjoint K3,3 blocks between tens."""

import gzip
import json
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

from three_by_three import HEAVY

from rowcaps import Form, System, total, verify

FILE = Path(__file__).with_suffix(".json.gz")
LEFT = {
    ("22201003", "01101000"): {(1, 2, 4)},
    ("12202003", "01101000"): {(0, 1, 2), (0, 1, 6), (1, 1, 2), (1, 2, 4), (1, 2, 5)},
    ("12202003", "10101000"): {(1, 2, 4)},
}


def rename(h, p):
    return sum(1 << p[j] for j in range(3) if h >> j & 1)


def cases():
    for code in sorted(HEAVY):
        ds = tuple(map(int, code))
        ps = [tuple(rename(h, p) for h in range(8)) for p in permutations(range(3))]
        ps = [p for p in ps if tuple(ds[i] for i in p) == ds]
        for w in product(*(range(d + 1) for d in ds)):
            if w[7] or sum(w) != 3:
                continue
            if any(w > tuple(w[i] for i in p) for p in ps):
                continue
            if any(sum(w[m] for m in range(8) if m & t) == 3 for t in (1, 2, 4)):
                continue
            yield code, "".join(map(str, w))


def crossings():
    for u in combinations_with_replacement(range(7), 3):
        if u[0] & u[1] & u[2]:
            continue
        if all(u <= tuple(sorted(rename(h, p) for h in u)) for p in permutations(range(3))):
            yield u


def model(code, part, cross=None):
    ds = tuple(map(int, code))
    w = tuple(map(int, part))
    B = [
        (m + 8 * u, n)
        for m, (d, h) in enumerate(zip(ds, w, strict=True))
        for u, n in enumerate([d - h, h])
        if n
    ]
    k = 4
    if cross is not None:
        if B[-1] != (7, 3):
            raise ValueError("common triple")
        B = B[:-1] + [(7 + 16 * h, 1) for h in cross]
        k = 6
    s = System()
    n = k + len(B)

    def a(i):
        return s.var("mass", i)

    def d(v, w):
        i, h = v
        j, l = w
        if h > l:
            return d(w, v)
        if h < 0:
            return s.one if l < 0 else a(j)
        p, q = sorted((i, j))
        ac = p < k <= q
        if ac:
            g = B[q - k][0]
            hit = g >> p & 1 if p < 3 else bool(g & 8 or g >> (p + 1) & 1)
            flex = p >= 3 and not hit and (cross is None or g & 7 != 7)
        else:
            hit = flex = False
        if h == l == 0 or (h == 0 and l == 2 and ac):
            if i == j:
                return a(i)
            return s.var("edge", p, q) if hit or flex else Form()
        if l == 1:
            return Form() if hit else s.var("P", p, q)
        if h == 1:
            return Form() if i == j and count[i] == 1 else s.var("mix", i, j)
        return s.var("T", p, q)

    count = ([1, 1, 1, 3] if k == 4 else [1] * 6) + [t for g, t in B]
    L = [(-1, -1)] + [(i, h) for i in range(n) for h in range(3)]
    G = [[d(u, v) for v in L] for u in L]
    s.blocks.append(G)

    def variance(L):
        m = sum(count[i] for i in L)
        if m < 2:
            return
        s.pos.append(
            (m - 1) * total(a(j) for j in L) - 8 * total(d((i, 1), (j, 2)) for i in L for j in L)
        )
        s.pos.append(
            (7 + m) * total(a(j) for j in L)
            - (m - 1) * s.one
            - 8 * total(d((i, 1), (j, 2)) for i in L for j in L)
        )

    for i, t in enumerate(count):
        s.pos.append(t * s.one - 9 * a(i))
        variance([i])
    for j in range(len(G)):
        for h in range(3):
            s.eq.append(G[0][j] - total(G[3 * i + 1 + h][j] for i in range(k, n)))
    X = list(range(3))
    U = list(range(3, k))
    Y = [j + k for j, (g, n) in enumerate(B) if g & 7 == 7]
    W = [j + k for j, (g, n) in enumerate(B) if g & 8]
    for t in (X, X + U, Y, W, Y + W):
        variance(t)
    x, y, u, v = (total(a(i) for i in group) for group in [X, Y, U, W])
    s.pos.extend([x - y, x - u, x - v, 9 * (x + u) - 5 * s.one, 9 * (y + v) - 5 * s.one])
    return s


def models():
    for key in cases():
        if key not in LEFT:
            yield key, model(*key)
        else:
            for c in crossings():
                if c not in LEFT[key]:
                    yield (*key, *c), model(*key, c)


def generate():
    from generate import round_dual, solve

    certs = []
    for key, s in models():
        z = solve(s)
        print(key, z.status, flush=True)
        c = round_dual(s, z)
        verify(s, c)
        certs.append((key, c))
    FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))


def check():
    certs = json.loads(gzip.decompress(FILE.read_bytes()))
    for (name, s), (label, cert) in zip(models(), certs, strict=True):
        if list(name) != label:
            raise ValueError(label)
        verify(s, cert)
    print("verified", len(certs), "disjoint-block tests")


if __name__ == "__main__":
    check()
