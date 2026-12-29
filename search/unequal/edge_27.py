"""One-sided endpoint charges at a putative 26 edges between ten and eleven."""

import gzip
import json
from itertools import product
from pathlib import Path

from low_cost import system
from rowcaps import total, verify

FILE = Path(__file__).with_suffix(".json.gz")

# Component edges indexed by binary masks, followed by possible locations
# of the singleton up to symmetry. The bound is in ten-thousandths.
ATTACH = [
    ((), (1,), 9000),
    ((3,), (1,), 14400),
    ((3, 5), (1, 2), 18750),
    ((3, 5, 6), (1,), 23900),
    ((3, 5, 9), (2,), 23900),
    ((3, 5, 10), (1, 4), 23900),
    ((3, 5, 6, 9), (2, 8), 28700),
    ((3, 6, 12, 9), (1,), 28700),
    ((3, 6, 12, 24), (1, 2, 4), 28700),
    ((3, 5, 9, 18), (2, 4, 16), 28700),
]


def restricted(masks, cost, degrees=None):
    k = max(masks).bit_length()
    if degrees is None:
        degrees = [3] * k
    full = (1 << k) - 1
    s = system(masks, full, cost)
    for j in range(k):
        n = degrees[j] - sum(m >> j & 1 for m in masks)
        u = total(s.var("mass", ("C", m)) for m in range(1, full + 1) if m >> j & 1)
        s.pos.append(n * s.one - 9 * u)
    return s


def models():
    yield "low singleton", restricted((1,), 10000, [2])
    for masks, positions, cost in ATTACH:
        for i in positions:
            yield "singleton", restricted(masks + (i,), cost)
    yield "two singletons", restricted((3, 1, 2), 24000)
    for i in (1, 4):
        yield "two singletons", restricted((3, 5, 2, i), 27500)
    for masks in [(3,), (3, 5)]:
        k = max(masks).bit_length()
        for d in product((1, 2, 3), repeat=k):
            if d[-1] < d[-2] or (k == 3 and d[0] == 1):
                continue
            deficit = 3 * k - sum(d)
            if 1 <= deficit <= 4:
                yield "small", restricted(masks, 3750 * len(masks) + 625 * deficit, d)
    for masks, low in [((3, 5, 9), 1), ((3, 5, 10), 0), ((3, 5, 10), 2)]:
        d = [3] * 4
        d[low] = 2
        yield "triple", restricted(masks, 13750, d)


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    n = 0
    for name, s in models():
        if create:
            ans = solve(s)
            print(name, ans.status, ans.z[0], flush=True)
            data.append(round_dual(s, ans))
        verify(s, data[n])
        n += 1
    if n != len(data):
        raise ValueError("unused data")
    print(n, "verified cost bounds")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
