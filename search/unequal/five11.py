"""Between a ten and an eleven, at most four low rows of the ten."""

import gzip
import json
from itertools import combinations_with_replacement, product
from pathlib import Path
from rowcaps import Form, System, total, verify
from verify_five_low import equations, forest
from verify_forest import target

FILE = Path(__file__).with_name("five11.json.gz")
SPECIAL = {"2111": 168, "221": 69}


def cases(code):
    p, q = code.count("2"), code.count("1")
    if p:
        yield -1
    yield -(2 * p + 1)
    for paths, isolated in product(
        combinations_with_replacement((0, 1, 2, 5), p), combinations_with_replacement((0, 1), q)
    ):
        mask = 0
        for bit in isolated:
            mask = 4 * mask + bit
        for bits in paths:
            mask = 8 * mask + bits
        if mask.bit_count() + 11 - (3 * p + 2 * q) >= 3:
            yield mask


def coarse(code, mask):
    names, eqs, bounds, obj = equations(code, mask, -1)
    s = System()

    def val(x):
        if x is None:
            return Form()
        if x == "state":
            return s.one
        return s.var(x)

    def form(c):
        return total(w * val(x) for x, w in c.items())

    s.eq.extend(form(c) for c in eqs)
    s.pos.extend(-1 * form(c) for c in bounds + [obj])
    s.blocks.append([[val(x) for x in line] for line in names])
    return s


def expanded(code, h, mask=None, free=0):
    """Include all eleven columns and optionally a seventh row."""
    edges = forest(code)
    n = 5 + len(code)
    rows = [sum(1 << j for j in e) for e in edges]
    rows.append(SPECIAL[code] + (((1 << h) - 1) << n))
    if mask is not None:
        rows.append(mask)
    m = len(rows)
    possible = rows[:]
    possible[-1] |= free
    s = System()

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
        across = l < m <= r
        if (a, b) == (0, 0) or (a == 0 and b == 2 and across):
            if i == j:
                return mass(i)
            return s.var("edge", l, r) if across and possible[l] >> (r - m) & 1 else Form()
        if b == 1:
            return Form() if across and rows[l] >> (r - m) & 1 else s.var("P", l, r)
        if a == 1:
            return Form() if i == j else s.var("mixed", i, j)
        if l != r and r < m and not possible[l] & possible[r]:
            return Form()
        return s.var("T", l, r)

    labels = [(-1, -1)] + [(i, a) for i in range(m + 11) for a in range(3)]
    G = [[dot(v, w) for w in labels] for v in labels]
    s.blocks.append(G)
    A = range(m, m + 11)
    for i in range(m + 11):
        s.pos.append(s.one - 9 * mass(i))
    for i in range(m):
        s.eq.append(mass(i) - total(dot((i, 0), (j, 0)) for j in A))
    for i in range(5, m):
        s.pos.append((10 - i) * mass(i) + total(mass(j) for j in range(i)) - s.one)
    if m == 7:
        s.pos.append(mass(5) - mass(6))

    def val(x):
        return s.one if x == "state" else s.var(*x)

    s.pos.append(total(-w * val(x) for x, w in target(m).items()))
    if m == 6:
        s.eq.append(s.one - total(mass(j) for j in A))
        for j in range(len(G)):
            for a in range(1, 4):
                s.eq.append(G[0][j] - total(G[3 * i + a][j] for i in A))
    return s


def models():
    for code in ("11111", "2111", "221"):
        for mask in cases(code):
            if mask != SPECIAL.get(code):
                yield (code, mask), coarse(code, mask)
                continue
            for h in range(7 - len(code)):
                if code == "2111" and h == 1:
                    for part in (0, 1, 2, 3, 7):
                        yield (code, mask, h, part), expanded(code, h, part, 2040)
                    for suffix in range(4):
                        yield (code, mask, h, 5, suffix), expanded(code, h, 5 + 8 * suffix, 2016)
                else:
                    yield (code, mask, h), expanded(code, h)


def generate():
    from generate import solve, round_dual

    certs = []
    for name, s in models():
        z = solve(s)
        print(name, z.status, flush=True)
        cert = round_dual(s, z)
        verify(s, cert)
        certs.append((name, cert))
    FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))


def check():
    certs = json.loads(gzip.decompress(FILE.read_bytes()))
    for (name, s), (label, cert) in zip(models(), certs, strict=True):
        if list(name) != label:
            raise ValueError(label)
        verify(s, cert)
    print("verified", len(certs), "five-row tests")


if __name__ == "__main__":
    check()
