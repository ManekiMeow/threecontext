"""Six-neighbor events in one ten have disjoint triples in the eleven."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    for left, right in [
        ((1, 2), (1, 2)),
        ((1, 2), (1, 3)),
        ((0, 1), (1, 2)),
        ((0, 1), (2, 3)),
        ((0, 1), (0, 1)),
        ((0, 1), (0, 2)),
    ]:
        yield "".join(map(str, left + right)), left, right


def system(left, right):
    # T = shared row, four private rows, remainder.
    # A = two roots and remainder. B = three common omissions,
    # one additional omission per root, five common contacts.
    n = [1] * 5 + [6, 1, 1, 8] + [1] * 5 + [5]
    c = [range(6), range(6, 9), range(9, 15)]
    ctx = {i: y for y, v in enumerate(c) for i in v}
    omitted = left + right

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 6:
            if j < 9:
                if j == 8:
                    return None
                if i == 0:
                    return 1
                return int((i - 1) // 2 == j - 6)
            if i == 5:
                return None
            if i == 0:
                return int(j < 12)
            return int((j < 12 and j - 8 != omitted[i - 1]) or j == 12 + (i - 1) // 2)
        if i < 8:
            return int(j in (13 - (i - 6), 14))
        return None

    autos = []
    for p in permutations(range(3)):
        for f in (0, 1):
            q = list(range(len(n)))
            q[6:8] = [6 + f, 7 - f]
            q[9:14] = [9 + i for i in p] + [12 + f, 13 - f]
            for a1, a2 in product((0, 1), repeat=2):
                q[1:5] = [
                    1 + 2 * f + a1,
                    2 + 2 * f - a1,
                    3 - 2 * f + a2,
                    4 - 2 * f - a2,
                ]
                if all(relation(i, j) == relation(q[i], q[j]) for i in q for j in q):
                    autos.append(q.copy())
    z = Cover(n, c, relation, autos)
    z.build()
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, left, right in cases():
        print(name)
        z = system(left, right)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 6
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
