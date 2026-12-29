"""An eight leaves at most one six between the tens at 31."""

import gzip
import json
import sys
from itertools import product
from pathlib import Path

from rowcaps import verify
from two_sevens import get, private

FILE = Path(__file__).with_suffix(".json.gz")


def coarse():
    for a, b, n in [(4, 2, 0), (3, 1, 1)]:
        for t in range(n + 1):
            for u, v in product(range(1, 3 - t), range(1, 5 - t)):
                if 3 <= u + v + t <= a + b + n:
                    yield a, b, n, u, v, t


def key(c):
    _, _, n, u, _, t = c
    if t or u == 1:
        return [(3,)]
    return [(1, 3), (2, 3)] if n else [(1, 3)]


def build(c, x, y=None):
    s = get(*c, x, y)
    assert s.pos[:2] == [2 * s.one - 27 * s.var("p", i) for i in [0, 1]]
    s.pos[:2] = [7 * s.one - 135 * s.var("p", 0), 5 * s.one - 54 * s.var("p", 1)]
    return s


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import round_dual, solve

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    i = 0

    def test(s):
        nonlocal i
        if create:
            z = solve(
                s, options={"static_regularization_constant": 1e-6, "direct_solve_method": "faer"}
            )
            data.append(round_dual(s, z) if z.z[0] < -1e-8 else None)
        cert = data[i]
        i += 1
        if cert is None:
            return False
        verify(s, cert)
        return True

    FINAL = {((3,), (3, 7, 12)), ((3,), (3, 13, 14)), ((1, 3), (3, 12))}
    pending = []
    extra = []
    for c in coarse():
        a, _, n, _, v, t = c
        for x in key(c):
            if test(build(c, x)):
                continue
            for y in private(a, n, v):
                if test(build(c, x, y)):
                    continue
                if n or (x, y) not in FINAL:
                    raise ValueError(c, x, y)
                pending.append((c, x, y))
            if t:
                for y in private(a, 0, v):
                    extra.append((c, x, y))
    for c, x, y in pending:
        s = build(c, x, y)
        s.pos.append(9 * s.var("p", 0) + 18 * s.var("p", 1) - 2 * s.one)
        if not test(s):
            raise ValueError(c, x, y)
    for c, x, y in extra:
        if not test(build(c, x, y)):
            raise ValueError(c, x, y)
    if i != len(data):
        raise ValueError("unused data")
    print(i, "tests", sum(q is not None for q in data), "certificates")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
