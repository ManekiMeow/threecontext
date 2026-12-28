"""Cost bounds ruling out seven low rows of an eleven toward a ten."""

import gzip
import json
from pathlib import Path

from low_cost import system
from rowcaps import total, verify

FILE = Path(__file__).with_suffix(".json.gz")

# Edge labels are binary masks as in rowcaps.py. Bounds in ten-thousandths.
SMALL = {
    # Trees with five edges, in the order used in the proof.
    "path5": ((3, 6, 12, 24, 48), 22500),
    "star5": ((3, 5, 9, 17, 33), 23750),
    "degree4": ((3, 5, 9, 17, 34), 23750),
    "two-degree3": ((3, 5, 9, 18, 34), 23750),
    "branches221": ((3, 5, 9, 18, 36), 23750),
    "branches311": ((3, 5, 9, 18, 48), 23750),
    # Cycles with at most two further edges.
    "triangle-leaf": ((3, 5, 6, 9), 19000),
    "triangle-fork": ((3, 5, 6, 9, 17), 25100),
    "triangle-separate": ((3, 5, 6, 9, 18), 25100),
    "triangle-path": ((3, 5, 6, 9, 24), 24500),
    "square-leaf": ((3, 6, 12, 9, 17), 25100),
    "cycle5": ((3, 6, 12, 24, 17), 24500),
    "cycle5-leaf": ((3, 6, 12, 24, 17, 33), 27600),
    "cycle6": ((3, 6, 12, 24, 48, 33), 27600),
}

# The selected component has four outside rows available.
# A further marked vertex j, when present, has C degree at most two.
INCIDENCE = {
    "edge": ((3,), None, 3810),
    "edge-low": ((3,), 0, 4400),
    "pair-center": ((3, 5), 0, 8800),
    "pair-end": ((3, 5), 1, 8800),
    "triangle-low": ((3, 5, 6), 0, 14300),
    "path-center": ((3, 5, 10), 0, 13900),
    "path-end": ((3, 5, 10), 2, 13900),
    "star-end": ((3, 5, 9), 1, 13900),
}


def incidence(masks, j, cost):
    full = (1 << max(masks).bit_length()) - 1
    s = system(masks, full, cost)
    qu = {i: s.var("mass", ("C", i)) for i in range(1, full + 1)}
    s.pos.append(4 * s.one - 9 * total(qu.values()))
    if j is not None:
        n = 2 - sum(i >> j & 1 for i in masks)
        s.pos.append(n * s.one - 9 * total(v for i, v in qu.items() if i >> j & 1))
    return s


def longer(kind):
    """Five consecutive edges of a path on seven vertices or a seven-cycle."""
    masks = (3, 6, 12, 24, 48)
    s = system(masks, 63, 0)
    s.pos.pop()

    def mass(side, j):
        return s.var("mass", (side, j))

    edges = total(mass("R", mask) for mask in masks)
    vertices = total(mass("A", 1 << j) for j in range(6))
    if kind == "cycle7":
        # Average over seven rotations of the five-edge path.
        s.pos.append(9 * (42 * edges + 35 * vertices) - 330 * s.one)
        return s

    # Average the two orientations of a six-edge path. The endpoint and
    # edge omitted at the right have the same averaged masses as the first.
    for j in (1, 2):
        s.eq.append(mass("A", 1 << j) - mass("A", 1 << (6 - j)))
        s.eq.append(mass("R", 3 << j) - mass("R", 3 << (5 - j)))

    def common(side, k):
        # Mask on vertices 1 through 5, excluding the four internal rows.
        u = mass(side, k) + mass(side, k + 1)
        if side == "C" and k == 2:
            u += mass("R", 3)
        return u

    for side in ("B", "C"):
        for j in range(2, 64, 2):
            h = int(f"{j:07b}"[::-1], 2)
            if j < h:
                s.eq.append(common(side, j) - common(side, h))
    s.pos.append(mass("C", 32) - mass("R", 3))
    # Contrary assumption: combined cost of all 13 events at most 2.63.
    w = edges + vertices + mass("R", 3) + mass("A", 1)
    s.pos.append(900 * w - 1037 * s.one)
    return s


def models():
    for name, (masks, cost) in SMALL.items():
        yield name, system(masks, (1 << max(masks).bit_length()) - 1, cost)
    for name in ("path6", "cycle7"):
        yield name, longer(name)
    for name, args in INCIDENCE.items():
        yield name, incidence(*args)


def run(create=False):
    if create:
        from generate import solve, round_dual

        data = {}
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    for name, s in models():
        if create:
            ans = solve(s)
            print(name, ans.status, ans.z[0], flush=True)
            data[name] = round_dual(s, ans)
        verify(s, data[name])
    if len(data) != len(SMALL) + len(INCIDENCE) + 2:
        raise ValueError("unused data")
    print(len(data), "verified cost bounds")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
