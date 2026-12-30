"""A single six across the two tens. See SIX_ADJACENT.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")
ID = list(range(19))
SWAP = [3, 4, 5, 0, 1, 2, 6] + list(range(13, 19)) + list(range(7, 13))


def cases():
    yield "adj22", 2, 2, None, None
    yield "adj23", 2, 3, None, None
    for j, t in product(range(4), range(2)):
        if (j, t) != (1, 1):
            yield f"oneadj{j}{t}", 3, 3, j, t
    yield "bothadj1", 3, 3, 1, 1


class Two(Cover):
    """Keep the difference directions of a second involution as well."""

    def restricted_gram(self, cols, dep):
        original = self.autos
        super().restricted_gram(cols, dep)
        self.autos = [original[0], original[2], original[1], *original[3:]]
        super().restricted_gram(cols, dep)
        self.blocks.pop()  # repeated sums
        self.autos = original


def system(left, right, j, t):
    # T = Y, Z, rest. A = x, four V, rest. B = b, four U, rest.
    assert (left, right, j, t) in [c[1:] for c in cases()]
    n = [1] * 6 + [5] + ([1] * 5 + [5]) * 2
    c = [range(7), range(7, 13), range(13, 19)]
    ctx = {i: h for h, v in enumerate(c) for i in v}
    both = (j, t) == (1, 1)
    if j is not None:
        mask = set(range(14, 14 + j))
        if t:
            mask.add(17)

    def contacts(h, k):
        h, k = sorted((h, k))
        if ctx[h] == ctx[k]:
            return 0
        if j is not None:
            # v_* is group 11. Its exact contacts in U determine those in Y.
            if h == 11 and 14 <= k <= 17:
                return int(k in mask)
            if h < 3 and k == 11:
                return int(mask <= {14 + h})
            if 3 <= h < 6 and k in mask:
                return 0
            if h == 6 and k == 11 and not mask:
                return 0
        if h < 7:
            if k == 7:
                return int(h < 3)
            if k == 13:
                return int(3 <= h < 6)
            if h < 3 and k >= 14:
                return int(k < 18 and (h >= left or k != 14 + h))
            if 3 <= h < 6 and k < 13:
                return int(k < 12 and (h - 3 >= right or k != 8 + h - 3))
            return None
        if h == 7:
            return int(k in (13, 18))
        if k == 13:
            return int(h == 12)
        return None

    def relation(h, k):
        q = contacts(h, k)
        if both:
            r = contacts(SWAP[h], SWAP[k])
            if r is not None:
                assert q is None or q == r
                return r
        return q

    def valid(g):
        return all(relation(x, y) == relation(g[x], g[y]) for x in ID for y in ID)

    if j is None:
        flip = SWAP
        if left != right:
            flip = ID.copy()
            for a in [0, 3, 8, 14, 16]:
                flip[a], flip[a + 1] = flip[a + 1], flip[a]
        autos = [ID, flip]
        proof = Cover
    else:
        perms = []
        for p, q in product(permutations(range(3)), repeat=2):
            g = ID.copy()
            for start, order in [(0, p), (3, q), (14, p), (8, q)]:
                g[start : start + 3] = [start + i for i in order]
            if valid(g):
                perms.append(g)
        autos = [ID]
        for side in (0, 3):
            autos.append(
                next(
                    g
                    for g in perms
                    if g[side : side + 3] != ID[side : side + 3]
                    and g[3 - side : 6 - side] == ID[3 - side : 6 - side]
                    and all(g[g[i]] == i for i in ID)
                )
            )
        autos += [g for g in perms if g not in autos]
        if both:
            assert len(autos) == 4
            autos += [[SWAP[i] for i in g] for g in autos]
            autos[2], autos[4] = autos[4], autos[2]
        proof = Two
    assert all(valid(g) and [n[i] for i in g] == n for g in autos)
    group = set(map(tuple, autos))
    assert len(group) == len(autos)
    assert all(tuple(p[i] for i in q) in group for p in group for q in group)
    z = proof(n, c, relation, autos)
    z.build()
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    certs = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for name, *args in cases():
        print(name)
        z = system(*args)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 10
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
