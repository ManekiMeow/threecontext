"""One ten cannot have both (3,6) and (4,6). See SIX_FOUR.md."""

import argparse
import gzip
import json
from functools import reduce
from itertools import combinations, permutations
from pathlib import Path

from six_into_eleven import OPEN, make, relabel, verify

FILE = Path(__file__).with_suffix(".json.gz")


def symmetries(seq):
    for p in permutations(range(5)):
        moved = relabel(seq, p)
        if sorted(moved) == list(seq):
            yield p, [seq.index(m) for m in moved]


def cases():
    yield "apart", ((), ())
    for seq in sorted(OPEN):
        for j in (1, 2):
            for subset in combinations(range(4), j):
                omitted = [seq[i] for i in subset]
                if any(m.bit_count() != 2 for m in omitted):
                    continue
                if reduce(int.__and__, omitted).bit_count() != 3 - j:
                    continue
                if all(
                    subset <= tuple(sorted(g[i] for i in subset))
                    for p, g in symmetries(seq)
                ):
                    yield (
                        "-".join(map(str, seq)) + "_" + "".join(map(str, subset)),
                        (seq, subset),
                    )


def apart():
    # T = three, four, rest. A = z,x,rest. B = V,U,rest.
    n = [3, 4, 3, 1, 1, 8, 5, 5, 1]
    c = [range(3), range(3, 6), range(6, 9)]

    def contacts(i, j):
        if j < 6:
            return None if j == 5 else int(i == j - 3)
        if i in (2, 5):
            return None
        if i < 2:
            return None if j == i + 6 else 0
        return int(j != i + 3)

    return make(n, c, contacts, [])


def system(seq, subset):
    if not seq:
        return apart()
    # T = four, private part of triple, rest. A = x,z,rest.
    # B = five positions of U, V minus U, rest.
    j = len(subset)
    private = reduce(int.__and__, (seq[i] for i in subset))
    n = [1] * 4 + [3 - j, 3 + j, 1, 1, 8] + [1] * 5 + [3 - j, 3 + j]
    c = [range(6), range(6, 9), range(9, 16)]

    def contacts(i, k):
        if k < 9:
            if k == 8:
                return None
            if k == 6:
                return int(i < 4)
            return int(i == 4 or i in subset)
        if i in (5, 8):
            return None
        if i < 4:
            return int(k < 14 and not (seq[i] & (1 << (k - 9))))
        if i == 4:
            if k == 15 or private & (1 << (k - 9)):
                return 0
            if k == 14 and j == 2:
                return 1
            return None
        if i == 6:
            return int(k >= 14)
        return int(k == 15 or bool(private & (1 << (k - 9))))

    def perms():
        for p, g in symmetries(seq):
            if tuple(sorted(g[i] for i in subset)) == subset:
                yield g + [4, 5, 6, 7, 8] + [9 + i for i in p] + [14, 15]

    return make(n, c, contacts, perms())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, case in cases():
        print(name)
        z = system(*case)
        if generate:
            import joint_solve as js

            dual = js.solve(
                z, {}, eps=1e-8, shift=True, reg=1e-6, chordal=name != "1-6-10-20_1"
            )
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 21
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
