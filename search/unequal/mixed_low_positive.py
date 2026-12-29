"""Strict expansion of positive direct overlaps. See MIXED_LOW_POSITIVE.md."""

import gzip
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from mixed_low import check, proj, propose, total

DEN = 10000

FILE = Path(__file__).with_suffix(".json.gz")


def middle():
    """Bounds with E measured in units of 9p."""
    E = Q(9, DEN)
    assert (1 - E) ** 2 > Q(8, 9)

    def plane(m, h):
        k = min((m - (1 + h) * j) ** 2 / (m * j) for j in range(1, m + 1))
        fee = 2 * (m + 1 - h)
        assert Q(0) <= h <= 2 and k + 4 <= fee
        return 18 * h * h, -2 - k, m + 1 - 8 * h, fee

    def both(m, h, H, f, g):
        a, b, c, z = plane(m, h)
        d, e, j, w = plane(10 - m, H)
        return (
            f * a + g * (d + 9 * (e + j)),
            f * b - g * j,
            f * c - g * e,
            f * z + g * w,
        )

    # At m=5,4 use d>=m-1 and m-1-2E<=u<=m.
    for m, h, H, f in [(5, Q(1), Q(1), 1), (4, Q(3, 4), Q(4, 3), 2)]:
        a, b, c, z = both(m, h, H, f, 1)
        assert b <= 0 and all(
            a + (m - 1) * b + u * c + z * E < 0 for u in (m - 1 - 2 * E, m)
        )
    for m in (2, 3):
        v = 10 - m
        a, b, c, z = both(m, Q(m - 1, 4), Q(v - 1, 4), v - 1, m - 1)
        # When d>=u, the upper bound sets d=u and takes the endpoints.
        assert b < 0 and all(a + (b + c) * u + z * E < 0 for u in (m - 1 - 2 * E, m))


def model(m, contacts):
    """Order the groups as all masks, z, R, U singletons, T, C."""
    r = (1 << m) + 1
    u = r + 1
    v = u + m + 1
    classes = (range(u), range(u, v), range(v, v + 1))
    n = [None] * (r - 1) + [1, 9 - m] + [1] * m + [None, None]

    def edge(i, j):
        i, j = sorted((i, j))
        if any(i in I and j in I for I in classes):
            return 0
        if j < v - 1:
            if i == r:
                return None
            if i == r - 1:
                if j - u < contacts:
                    return 1
                return 0 if contacts == 1 else None
            return int(bool(i & (1 << (j - u))))
        return None

    s = proj(classes, n, edge)
    for i in range(r - 1):
        mass = total(s.var("u", i, u + j) for j in range(m) if i & (1 << j))
        e = s.var("leak", i)
        s.pos.append(mass - s.var("p", i) + e)
        s.pos.append(e)
    s.pos.append(s.one - DEN * total(s.var("leak", i) for i in range(r - 1)))
    return s


def run(generate=False):
    middle()
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for m in (2, 3):
        for contacts in (1, 2):
            s = model(m, contacts)
            key = f"{m}-{contacts}"
            if generate:
                cert = propose(s)
                if cert is None:
                    raise ValueError(key)
                data[key] = cert
            else:
                check(s, data.pop(key))
            print(
                m,
                contacts,
                len(s.ids),
                "variables",
                len(s.blocks[0]),
                "Gram order",
                flush=True,
            )
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    elif data:
        raise ValueError("unexpected certificate")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    run("--generate" in sys.argv)
