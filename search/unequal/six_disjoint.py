"""Two sixes from one ten into the other, with disjoint triples. See SIX_DISJOINT.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")

# In these cases use only one involution to retain additional Gram directions.
SMALL = {
    "33000",
    "33100",
    "33111",
    "33212",
    "33233",
    "22000",
    "22100",
    "22111",
    "22233",
}


def cases():
    for l, r in [(3, 3), (2, 2), (2, 3)]:
        for h in range(3):
            for p, q in product(range(1 << h), repeat=2):
                if l - p.bit_count() > 4 - h or r - q.bit_count() > 4 - h:
                    continue
                orbit = [(p, q)]
                if h == 2:
                    orbit.append(tuple(2 * (i % 2) + i // 2 for i in (p, q)))
                if l == r:
                    orbit += [(v, u) for u, v in orbit]
                if (p, q) == min(orbit):
                    yield f"{l}{r}{h}{p}{q}", (l, r, h, p, q)


def system(case):
    l, r, h, p, q = case
    # T = two triples then five events. A = two marks and eight events.
    # B = union of the four-sets then their common complement.
    sets = [list(range(10, 14)), list(range(10, 10 + h)) + list(range(14, 18 - h))]
    lists = []
    masks = []
    for a, cols, j in zip((p, q), sets, (l, r), strict=True):
        inds = [i for i in range(h) if (a >> i) & 1]
        inds += list(range(h, h + j - len(inds)))
        assert len(inds) == j and max(inds) < 4
        masks.append({cols[i] for i in inds})
        lists += [set(cols) - {cols[i]} for i in inds] + [set(cols)] * (3 - j)
    w = 18 - h
    n = [1] * 6 + [5, 1, 1, 8] + [1] * (8 - h) + [2 + h]
    c = [range(7), range(7, 10), range(10, w + 1)]
    ctx = {i: y for y, v in enumerate(c) for i in v}

    def relation(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < 7:
            if j < 10:
                if j == 9:
                    return None
                return int(i // 3 == j - 7)
            if i == 6:
                return None
            return int(j in lists[i])
        if i == 9:
            return None
        return int(j not in sets[i - 7])

    # Permute the common columns and each private part, possibly exchanging
    # the two marks, and require the families of omitted columns to match.
    autos = []
    for f in (0, 1):
        for x, y, z in product(
            permutations(range(10, 10 + h)),
            permutations(sets[f][h:]),
            permutations(sets[1 - f][h:]),
        ):
            g = list(range(7)) + [7 + f, 8 - f, 9] + list(x + y + z) + [w]
            if any({g[i] for i in masks[k]} != masks[k ^ f] for k in (0, 1)):
                continue
            for i, L in enumerate(lists):
                g[i] = lists.index({g[j] for j in L})
            assert len(set(g)) == len(g)
            assert all(relation(i, j) == relation(g[i], g[j]) for i in g for j in g)
            autos.append(g)
    if "".join(map(str, case)) in SMALL:
        identity = list(range(len(n)))
        inv = [g for g in autos if g != identity and all(g[g[i]] == i for i in g)]
        autos = [identity, max(inv, key=lambda g: sum(v != i for i, v in enumerate(g)))]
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
    for name, case in cases():
        print(name)
        z = system(case)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 31
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
