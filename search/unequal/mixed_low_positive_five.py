"""At least 26 strictly positive entries from any ten to any side."""

import gzip
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from fiveany import SPECIAL, cases, forest, target
from mixed_low import Form, propose, total
from rowcaps import System, residual

DEN = 150000

FILE = Path(__file__).with_suffix(".json.gz")


def tail(s, mass, terms, mask):
    """Terms are all displayed entries. The omitted entries are nonpositive."""
    s.pos.append(total(terms) - mass)
    for i, t in enumerate(terms):
        if not (mask >> i) & 1:
            s.pos.append(-1 * t)


def triple(masks):
    """Each root row now has two positive entries and arbitrary nonpositive others."""
    s = System()
    k = max(masks).bit_length()
    A = [("A", 1 << i) for i in range(k)]
    R = [("R", m) for m in masks]
    B = [("B", m) for m in range(1, 1 << k)]
    C = [("C", m) for m in range(1, 1 << k)]

    def mass(i):
        return s.var("mass", i)

    def dot(i, j):
        if i is None or j is None:
            return s.one if i == j else mass(j if i is None else i)
        if i == j:
            return mass(i)
        side, x = i
        other, y = j
        if side == other or {side, other} == {"R", "C"}:
            return Form()
        if {side, other} != {"A", "R"} and bool(x & y) != ("A" in (side, other)):
            return Form()
        return s.var("dot", *sorted((i, j)))

    cols = [None] + A + R + B + C
    s.blocks.append([[dot(i, j) for i in cols] for j in cols])
    for i in A:
        for J in B, R + C:
            s.eq.append(mass(i) - total(dot(i, j) for j in J))
    for i in R:
        tail(s, mass(i), [dot(i, j) for j in A], i[1])
    s.pos.append(1000 * total(mass(i) for i in R) - 255 * s.one)
    return s


def marked(code, mask, extra=None, free=0):
    """Display five rows with two positive entries, one or two outside rows and columns."""
    rows = [sum(1 << j for j in e) for e in forest(code)]
    n = 5 + len(code)
    all_bits = (1 << n) - 1
    possible = [all_bits] * 5
    rows.append(mask if mask >= 0 else rows[-mask - 1])
    possible.append(mask if mask >= 0 else all_bits)
    if extra is not None:
        rows.append(extra)
        possible.append(extra | free)
    m = len(rows)
    s = System()

    def mass(i):
        return s.var("mass", i)

    def entry(i, j):
        return s.var("edge", i, j) if possible[i] >> (j - m) & 1 else Form()

    def dot(left, right):
        i, a = left
        j, b = right
        if a > b:
            return dot(right, left)
        if a == -1:
            return s.one if b == -1 else mass(j)
        l, r = sorted((i, j))
        across = l < m <= r
        if a == 0 and (b == 0 or (b == 2 and across)):
            if i == j:
                return mass(i)
            return entry(l, r) if across else Form()
        if b == 1:
            return Form() if across and rows[l] >> (r - m) & 1 else s.var("P", l, r)
        if a == 1:
            return Form() if i == j else s.var("mixed", i, j)
        return s.var("T", l, r)

    columns = [(-1, -1)] + [(i, a) for i in range(m + n) for a in range(3)]
    s.blocks.append([[dot(x, y) for y in columns] for x in columns])
    for i in range(m + n):
        s.pos.append(s.one - 9 * mass(i))
    for i in range(5):
        tail(s, mass(i), [entry(i, j) for j in range(m, m + n)], rows[i])
    for i in range(5, m):
        s.pos.append((10 - i) * mass(i) + total(mass(j) for j in range(i)) - s.one)
    if extra is not None:
        s.pos.append(mass(5) - mass(6))

    def val(x):
        return s.one if x == "state" else s.var(*x)

    s.pos.append(total(-w * val(x) for x, w in target(m).items()))
    return s


def patterns():
    """Additional masks are the marked contacts and the undecided positions on row seven."""
    path = (0, 1, 2, 3, 5, 7)
    for code in ("11111", "2111", "221"):
        for mask in cases(code):
            if mask != SPECIAL.get(code):
                yield code, mask
                continue
            for v in path:
                if code == "2111" and v in (2, 5):
                    for z in (2, 3):
                        yield code, mask, v + 8 * z, 480
                    for y in (0, 1, 5, 21):
                        yield code, mask, v + 8 * y, 0
                elif code == "2111" and v == 0:
                    for z in range(4):
                        yield code, mask, 8 * z, 480
                elif code == "221" and v == 0:
                    for z in path:
                        yield code, mask, 8 * z, 192
                else:
                    yield code, mask, v, (1 << (5 + len(code))) - 8


def systems():
    for masks in [(3, 5, 10), (3, 5, 9)]:
        yield str(masks), triple(masks)
    for name in patterns():
        yield str(name), marked(*name)


def robust(s, cert):
    """The sum of violations of nonnegative rows is at most 1/DEN."""
    c, r = residual(s, cert)
    gap = -(c + sum(map(abs, r.values())))
    if DEN * gap <= max(cert["nonnegative"]):
        raise ValueError("tail allowance is not verified")


def scalars():
    e = Q(1, DEN)
    q = Q(2209, 23425)
    k = Q(38116, 23425)
    assert e <= Q(1, 10000) and k < 2
    assert max(Q(1, 25) + 4 * q, Q(255, 1000) + 2 * q) + k * e < Q(4, 9)
    # A row with at most one retained entry has tail after it at most e.
    assert 4 * Q(1, 25) ** 2 > Q(4, 3) * e
    assert 1 - 9 * (Q(1, 25) + 4 * e) > Q(63, 100)
    assert 1 - 9 * (q + k * e) > Q(15, 100)
    assert 1 - 9 * e > Q(99, 100)


def run(generate=False):
    scalars()
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    count = 0
    for name, s in systems():
        if generate:
            cert = propose(s)
            if cert is None:
                raise ValueError(name)
            data[name] = cert
            print(name, flush=True)
        else:
            cert = data.pop(name)
        robust(s, cert)
        count += 1
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    elif data:
        raise ValueError("unexpected certificate")
    print(count, "verified positive support tests")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    run("--generate" in sys.argv)
