"""Small connected two-neighbor patterns with charges on selected endpoints."""

import gzip
import json
from pathlib import Path
from rowcaps import model, total, verify

FILE = Path(__file__).with_suffix(".json.gz")

# Edges are two-bit masks. The second field is the mask of charged endpoints.
# Last field is a strict lower bound on the deficit, in ten-thousandths.
TESTS = {
    "edge": ((3,), 3, 3780),
    "edge-root": ((3,), 1, 2480),
    "pair": ((3, 5), 7, 8220),
    "pair-root0": ((3, 5), 6, 6455),
    "pair-root1": ((3, 5), 5, 6650),
    "path": ((3, 5, 10), 15, 13230),
    "star": ((3, 5, 9), 15, 13500),
    "path-root0": ((3, 5, 10), 14, 11750),
    "path-root2": ((3, 5, 10), 11, 11730),
    "star-root0": ((3, 5, 9), 14, 12020),
    "star-root1": ((3, 5, 9), 13, 11770),
    "path-four": ((3, 6, 12, 24), 31, 18300),
    "star-four": ((3, 5, 9, 17), 31, 19690),
    "fork-four": ((3, 5, 9, 18), 31, 18990),
    "triangle": ((3, 5, 6), 7, 13700),
    "square": ((3, 6, 12, 9), 15, 19400),
}


def system(masks, marks, cost):
    s = model(masks, 0, 1)
    n = max(masks).bit_length()
    q = total(s.var("mass", ("R", mask)) for mask in masks)
    w = total(s.var("mass", ("A", 1 << j)) for j in range(n) if marks >> j & 1)
    s.pos = [s.one - 9 * s.var("mass", ("A", 1 << j)) for j in range(n)]
    units = len(masks) + marks.bit_count()
    s.pos.append(90000 * (q + w) - (10000 * units - cost) * s.one)
    return s


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = {}
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    for name, args in TESTS.items():
        s = system(*args)
        if create:
            ans = solve(s)
            print(name, ans.status, ans.z[0], flush=True)
            data[name] = round_dual(s, ans)
        verify(s, data[name])
    if set(data) != set(TESTS):
        raise ValueError("unused data")
    print(len(data), "verified endpoint deficit inequalities")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
