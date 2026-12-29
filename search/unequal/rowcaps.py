"""Unscaled local Gram inequalities for arbitrary context sizes."""

import gzip
import json
from pathlib import Path
from unequal import Form, total, System
from verify import residual

FILE = Path(__file__).with_name("rowcaps.json.gz")


def model(masks, upper_num, upper_den, small_mask=None, absent=False):
    """Distinguish C rows with the specified complete A-neighbourhoods."""
    k = max(masks).bit_length()
    s = System()  # no global moments beyond the constant
    A = [("A", 1 << i) for i in range(k)]
    B = [("B", m) for m in range(1, 1 << k)]
    R = [("R", m) for m in masks]
    C = [("C", m) for m in range(1, 1 << k)]
    state = ("state", 0)

    def mass(x):
        return s.one if x == state else s.var("mass", x)

    def dot(x, y):
        if x == y or y == state:
            return mass(x)
        if x == state:
            return mass(y)
        d, m = x
        e, n = y
        if d == e or {d, e} == {"R", "C"}:
            return Form()
        if bool(m & n) != ("A" in (d, e)):
            return Form()
        return s.var("dot", *sorted([x, y]))

    vs = [state] + A + R + B + C
    s.blocks.append([[dot(x, y) for y in vs] for x in vs])
    for a in A:
        for cols in (B, R + C):
            s.eq.append(mass(a) - total(dot(a, b) for b in cols))
    for c in R:
        s.eq.append(mass(c) - total(dot(c, a) for a in A))
    s.pos.append(upper_den * total(mass(c) for c in R) - upper_num * s.one)
    if small_mask is not None:
        m = mass(("C", small_mask))
        if absent:
            s.eq.append(m)
        else:
            s.pos.append(s.one - 9 * m)
    return s


CASES = {
    "cubic": ((7,), 71, 640),
    "isolated": ((3,), 93, 1000, 1),
    "path": ((3, 5), 1793, 10000),
    "center": ((3, 5), 176, 1000, 1, True),
    "ends": ((3, 5), 177, 1000, 6),
    "triangle": ((3, 5, 6), 255, 1000),
    "star": ((3, 5, 9), 255, 1000),
    "long": ((3, 5, 10), 255, 1000),
}


def verify(s, cert):
    c, r = residual(s, cert)
    if c + sum(map(abs, r.values())) >= 0:
        raise ValueError("unverified")


def generate():
    from generate import solve, round_dual

    certs = {}
    for name, args in CASES.items():
        s = model(*args)
        z = solve(s)
        print(name, z.status, z.z[0], flush=True)
        cert = round_dual(s, z)
        verify(s, cert)
        certs[name] = cert
    FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))


def check():
    certs = json.loads(gzip.decompress(FILE.read_bytes()))
    for name, args in CASES.items():
        s = model(*args)
        verify(s, certs[name])
        print(name, len(s.blocks[0]), "OK")


if __name__ == "__main__":
    check()
