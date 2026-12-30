"""Test the position common to all three lists when all differences have size two. See SIX_COMPANION.md."""

import argparse
import gzip
import json
from itertools import permutations
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def system(k, h, number, common):
    cells = {
        name: size
        for name, size in zip(
            ("both", "K", "Z", "rest"),
            [common, k - common, number - common, 7 - k - number + common],
        )
        if size
    }
    x = 3 + len(cells)
    b = x + 6
    n = [1, 1, 1] + list(cells.values()) + [1, 1, 2, 2, 2, 3] + [1, 1, 1, 1, h, 6 - h]
    c = [range(x), range(x, b), range(b, b + 6)]
    ctx = {i: h for h, a in enumerate(c) for i in a}

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 3:
            return int(j in (x, x + 1, x + 2 + i) or b <= j < b + 4 and j != b + i)
        if i < x:
            name = list(cells)[i - 3]
            K = name in ("K", "both")
            Z = name in ("Z", "both")
            if j in (x, x + 1):
                return int(j == x + 1 and K)
            if j == b + 3:
                return int(Z)
            if Z and j == x + 5:
                return 0
            if K and j == b + 5:
                return 0
            if K and j == b + 4 and min(k, h) == 1:
                return 1
            return None
        if i in (x, x + 1):
            return int(j == b + 5 or j == b + 4 and i == x)
        if j >= b + 4:
            return None
        if i < x + 5:
            return int(j == b + i - x - 2)
        if j == b + 3:
            return 1
        return None

    ids = list(range(len(n)))
    autos = []
    for p in permutations(range(3)):
        g = ids[:]
        for start in [0, x + 2, b]:
            g[start : start + 3] = [start + h for h in p]
        assert all(n[i] == n[g[i]] for i in ids)
        assert all(relation(i, j) == relation(g[i], g[j]) for i in ids for j in ids)
        autos.append(g)
    z = Cover(n, c, relation, autos)
    z.build()
    return z


def cases():
    for k, h in [(1, 2), (1, 3), (2, 2), (2, 3)]:
        for number in (0, 1, 2):
            for common in range(min(k, number) + 1):
                if (k, h) == (2, 2) or common:
                    yield (
                        f"Xstar{k}{h}{number}{common}",
                        dict(k=k, h=h, number=number, common=common),
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, options in cases():
        z = system(**options)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert set(certs) == {name for name, _ in cases()}
    print("Certificates checked", len(certs))
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
