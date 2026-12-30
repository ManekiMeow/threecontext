"""Restrictions on sixes towards the eleven. See SIX_INTO_ELEVEN.md."""

import argparse
import gzip
import json
from functools import reduce
from itertools import combinations, permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify

FILE = Path(__file__).with_suffix(".json.gz")

OPEN = {
    (1, 2, 12, 20),
    (1, 6, 10, 18),
    (1, 6, 10, 20),
    (3, 5, 6, 24),
    (3, 5, 9, 18),
    (3, 5, 10, 20),
}


def relabel(seq, p):
    return [sum(1 << p[i] for i in range(5) if (m >> i) & 1) for m in seq]


def patterns(k):
    masks = [i for i in range(32) if i.bit_count() <= 2]
    for seq in combinations(masks, k):
        if reduce(int.__and__, seq):
            continue
        if sum((m ^ n).bit_count() == 1 for m, n in combinations(seq, 2)) > 1:
            continue
        if all(seq <= tuple(sorted(relabel(seq, p))) for p in permutations(range(5))):
            yield seq


def cases():
    for seq in patterns(4):
        if seq not in OPEN:
            yield "-".join(map(str, seq)), seq
    yield "pair", ()


def make(n, c, contacts, perms):
    ctx = {i: y for y, v in enumerate(c) for i in v}

    def relation(i, j):
        if ctx[i] == ctx[j]:
            return 0
        return contacts(*sorted((i, j)))

    ids = list(range(len(n)))
    autos = [ids]
    for g in perms:
        if g != ids and all(g[g[i]] == i for i in ids):
            assert [n[i] for i in g] == n
            assert all(relation(x, y) == relation(g[x], g[y]) for x in ids for y in ids)
            autos.append(g)
    if len(autos) > 1:
        autos = [ids, max(autos[1:], key=lambda q: sum(q[i] != i for i in ids))]
    z = Cover(n, c, relation, autos)
    z.build()
    return z


def system(seq):
    if not seq:
        return pair()
    # T = Y, rest. A = x, rest. B = U, rest.
    k = len(seq)
    b = k + 3
    n = [1] * k + [10 - k, 1, 9] + [1] * 5 + [6]
    c = [range(k + 1), range(k + 1, b), range(b, b + 6)]

    def contacts(i, j):
        if i <= k:
            if j == k + 1:
                return int(i < k)
            if j == k + 2 or i == k:
                return None
            return int(j < b + 5 and not seq[i] & (1 << (j - b)))
        if i == k + 1:
            return int(j == b + 5)
        return None

    def perms():
        for p in permutations(range(5)):
            moved = relabel(seq, p)
            if sorted(moved) == list(seq):
                yield (
                    [seq.index(m) for m in moved]
                    + [k, k + 1, k + 2]
                    + [b + i for i in p]
                    + [b + 5]
                )

    return make(n, c, contacts, perms())


def pair():
    # T = common triple, p, q, rest. A = x, x', rest.
    # B = common four, u, u', rest.
    n = [1] * 5 + [5, 1, 1, 8] + [1] * 6 + [5]
    c = [range(6), range(6, 9), range(9, 16)]

    def contacts(i, j):
        if i < 6 and j < 9:
            if j == 8:
                return None
            return int(i < 3 or i == 3 + j - 6)
        if i in (5, 8):
            return None
        if i < 3:
            return int(j < 13 and j != 9 + i)
        if i in (3, 4):
            return None if j < 13 else int(j == 13 + i - 3)
        return int(j == 15 or j == 14 - (i - 6))

    def perms():
        for p, s in product(permutations(range(3)), range(2)):
            g = list(range(16))
            g[:3] = list(p)
            g[9:12] = [9 + i for i in p]
            if s:
                for j in (3, 6, 13):
                    g[j], g[j + 1] = g[j + 1], g[j]
            yield g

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
        z = system(case)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 19
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
