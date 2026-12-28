"""One near-extremal pair per ten, for each fixed target."""

import gzip
import json
from pathlib import Path

from unequal import Bank, Form, total
from verify import residual

FILE = Path(__file__).with_suffix(".json.gz")


def mass_bound():
    # The two matrices of COMMON.md, with five events outside K.
    s = Bank((10, 10, 11))
    t = s.one
    p, q, r, b, c, d, e, f, h, l, m, n, o, x, y = [
        s.var(ch) for ch in "pqrbcdefhlmnoxy"
    ]
    z = Form()
    G = [
        [t, p, q, p - r, h, p - h, q, q],
        [p, p, r, b, c, d, r, z],
        [q, r, q, z, z, z, e, f],
        [p - r, b, z, b, x, z, l, m],
        [h, c, z, x, c, z, n, z],
        [p - h, d, z, z, z, d, o, z],
        [q, r, e, l, n, o, e, y],
        [q, z, f, m, z, z, y, f],
    ]
    J = [[p, b, c], [b, b, z - x], [c, z - x, c]]
    s.blocks = [G, J]
    s.pos = [9 * p - t - 8 * x, 12 * q - 4 * t - 8 * y, 25 * p - 4 * t]
    return s


def shared(h):
    # Three rows, then four target groups: free, xy only, xz only, xyz.
    s = Bank((10, 10, 11))
    z = Form()
    masks = (None, 3, 5, 7)
    sizes = (1, 1, 1, h, 5 - h, 5 - h, None)

    def mass(i):
        return s.var("mass", i)

    def dot(v, w):
        i, a = v
        j, b = w
        if a > b:
            return dot(w, v)
        if a == -1:
            return s.one if b == -1 else mass(j)
        l, r = sorted((i, j))
        across = l < 3 <= r
        mask = masks[r - 3] if across else None
        if (a, b) == (0, 0) or (a == 0 and b == 2 and across):
            if i == j:
                return mass(i)
            return (
                s.var("edge", l, r) if across and (mask is None or mask >> l & 1) else z
            )
        if b == 1:
            return (
                z if across and mask is not None and mask >> l & 1 else s.var("P", l, r)
            )
        if a == 1:
            return z if i == j and sizes[i] == 1 else s.var("mix", i, j)
        return s.var("T", l, r)

    ls = [(-1, -1)] + [(i, a) for i in range(7) for a in range(3)]
    s.blocks = [[[dot(i, j) for i in ls] for j in ls]]
    for i in range(6):
        s.pos.append(sizes[i] * s.one - 9 * mass(i))
    for a in range(3):
        for j in ls:
            s.eq.append(dot(j, (-1, -1)) - total(dot(j, (i, a)) for i in range(3, 7)))

    def cut(U, n, comp=None):
        p = total(mass(i) for i in U)
        cross = total(dot((i, 1), (j, 2)) for i in U for j in U)
        if n is not None:
            s.pos.append((n - 1) * p - 8 * cross)
        if comp is not None:
            s.pos.append((comp - 9) * s.one + (17 - comp) * p - 8 * cross)

    for U in [[0, 1], [0, 2], [1, 2], [0, 1, 2]]:
        cut(U, len(U), 10 - len(U))
    for i in (3, 4, 5):
        cut([i], sizes[i])
    cut([6], None, 10 - h)
    cut([4, 6], None, 5)
    s.dedup()
    return s


def cases():
    yield "pair mass", mass_bound()
    for h in range(1, 5):
        yield h, shared(h)


def check(s, cert):
    c, r = residual(s, cert)
    if c + sum(map(abs, r.values())) >= 0:
        raise ValueError("bad residual")


def generate():
    from generate import round_dual, solve

    for _, s in cases():
        cert = round_dual(s, solve(s))
        check(s, cert)
        yield cert


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        for (case, s), cert in zip(cases(), json.load(f), strict=True):
            check(s, cert)
            print("verified", case)
