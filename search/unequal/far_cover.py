"""Far pairs of mass at least 1/9 miss at least five events. See FAR_COVER.md."""

import argparse
import gzip
import json
from pathlib import Path

from six_from_eleven import Cover, verify
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")
CASES = ((0, 5), (1, 3), (2, 2))


def system(a, b):
    # The first context consists of x, y and the remaining group.
    # In each partner context use the x and y lists, then uncovered
    # individual events, allowing padding with zero columns.
    cells = [(side, r) for side, n in enumerate((3, 2 + a, 2 + b)) for r in range(n)]
    classes = [[i for i, (side, _) in enumerate(cells) if side == c] for c in range(3)]

    def relation(i, j):
        (g, r), (h, t) = sorted([cells[i], cells[j]])
        if g == h:
            return 0
        if g == 0:
            return int(r == t) if r < 2 else None
        if r == t and r < 2:
            return 0
        return None

    # Only the singleton flags enter gram(). A 2 marks an unrestricted
    # group. There are no cardinality tests or energy coordinates.
    flags = [1 if ((side == 0) == (r < 2)) else 2 for side, r in cells]
    z = Cover(flags, classes, relation, [list(range(len(flags)))])
    cols = [(i, i) for i in z.V] + [(i, h) for h in z.V for i in z.N[h]]
    deleted = set()
    for h in z.V:
        for J in classes:
            if h in J:
                continue
            sources = [i for i in J if relation(i, h) != 0]
            for x in cols:
                z.eq.append(
                    z.gram(x, (h, h)) - total(z.gram(x, (i, h)) for i in sources)
                )
            deleted.add((max(sources, key=flags.__getitem__), h))
    for J in classes[1:]:
        i = max(J, key=flags.__getitem__)
        deleted.add((i, i))
    z.restricted_gram(cols, deleted)
    for J in classes:
        z.eq.append(total(z.p(i) for i in J) - z.one)
    z.pos = [9 * (z.p(0) + z.p(1)) - z.one]
    z.dedup()
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for a, b in CASES:
        tag = f"{a}{b}"
        z = system(a, b)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[tag] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[tag])
    assert len(certs) == 3
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
