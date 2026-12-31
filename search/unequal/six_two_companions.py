"""At most two companions of a six between tens. See SIX_TWO_COMPANIONS.md."""

import argparse
import gzip
import json
from itertools import permutations, product
from pathlib import Path

from six_from_eleven import Cover, verify
from six_four_positions import REMAINING

FILE = Path(__file__).with_suffix(".json.gz")


def cases():
    yield (2, None)
    for lists in REMAINING[2]:
        yield 2, lists
    for extra in (2, 3):
        yield 3, extra


def key(ell, choice):
    if ell == 3:
        return f"zm_4_111_{choice}3"
    return "zl2" if choice is None else "zf" + "_".join(choice)


def build(ell, choice):
    if ell == 3:
        return companion(choice)
    return positions(choice)


def positions(choice):
    """Two indexed positions. Label the unindexed lists by their members of E."""
    split = choice is not None
    lists = [set(map(int, r)) for r in (*choice, "012", "013")] if split else None
    v = 10 if split else 8
    b = v + 10
    # z, three companions, two D, E. V, u, w. Z and its complement.
    n = ([1] * 10 if split else [1] * 6 + [3, 1]) + [1] * 13 + [8]
    c = [range(v), range(v, b), range(b, b + 4)]
    ctx = {i: p for p, g in enumerate(c) for i in g}

    def rel(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < v:
            if j < v + 4:
                if i < 6:
                    return int(i >= 4 and i - 4 == j - v)
                if split:
                    return int(i - 6 in lists[j - v])
                if j == v + 3:
                    return 1
                if j == v + 2:
                    return int(i == 6)
                return None
            if j < b:
                if i == 0:
                    return 1
                if i < 4:
                    return int((i - 1 == (j - v - 4) % 3) == (j < v + 7))
            if b <= j < b + 3:
                return int(i < 4 or 4 <= i < 6 and i - 4 == j - b)
            if j >= b + 3 and i == 0:
                return 0
            return None
        if j < b + 3:
            return int(i < v + 4 and (j - b == 2 or i - v != j - b))
        return None

    autos = []
    for p, r, q in product(
        permutations(range(2)),
        permutations(range(2, 4)) if split else [(2, 3)],
        permutations(range(4)) if split else [()],
    ):
        if split and any(
            set(q[k] for k in lists[j]) != lists[a] for j, a in enumerate(p + r)
        ):
            continue
        for w in permutations(range(3)):
            g = list(range(len(n)))
            for start in [4, v, b]:
                g[start : start + 2] = [start + i for i in p]
            for start in [1, v + 4, v + 7]:
                g[start : start + 3] = [start + i for i in w]
            if split:
                g[v + 2 : v + 4] = [v + i for i in r]
                g[6:10] = [6 + i for i in q]
            autos.append(g)
    y = Cover(n, c, rel, autos)
    y.build()
    for i in (1, 2, 3):
        y.pos.append(8 * y.one - 45 * (y.p(0) + y.p(i)))
    y.pos.append(7 * y.one - 20 * sum((y.p(i) for i in range(4)), 0 * y.one))
    for i in range(2):
        y.pos.append(8 * y.one - 45 * (y.p(b + i) + y.p(b + 2)))
    y.dedup()
    return y


def companion(k):
    """Three indexed positions. Mark one companion with k extra neighbors in B."""
    # A z,a,rest of S,D1,D2,D3,E. T V,H,Q-H. B Z,K,remaining.
    n = [1, 1, 2, 1, 1, 1, 3] + [1] * 4 + [3, 3] + [1] * 3 + [k, 8 - k]
    v, b = 7, 13
    c = [range(v), range(v, b), range(b, b + 5)]
    ctx = {i: p for p, g in enumerate(c) for i in g}

    def rel(i, j):
        i, j = sorted((i, j))
        if ctx[i] == ctx[j]:
            return 0
        if i < v:
            if j < v + 4:
                if i < 6:
                    return int(i >= 3 and i - 3 == j - v)
                if j == v + 3:
                    return 1
            if v + 4 <= j < b:
                if i == 0:
                    return 1
                if i == 1:
                    return int(j == v + 5)
            if b <= j < b + 3:
                return int(i < 3 or 3 <= i < 6 and i - 3 == j - b)
            if j >= b + 3:
                if i == 0:
                    return 0
                if i == 1:
                    return int(j == b + 3)
            return None
        if j < b + 3:
            return int(i < v + 4 and i - v != j - b)
        if j == b + 3 and i == v + 5:
            return 0
        return None

    autos = []
    for p in permutations(range(3)):
        g = list(range(len(n)))
        for start in [3, v, b]:
            g[start : start + 3] = [start + i for i in p]
        autos.append(g)
    y = Cover(n, c, rel, autos)
    y.build()
    y.pos.append(8 * y.one - 45 * (y.p(0) + y.p(1)))
    y.pos.append(16 * y.one - 45 * (2 * y.p(0) + y.p(2)))
    y.dedup()
    return y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions")
    certs = {} if args.generate else json.loads(gzip.decompress(FILE.read_bytes()))
    for case in cases():
        name = key(*case)
        z = build(*case)
        print(name, flush=True)
        if args.generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        verify(z, certs[name])
    assert len(certs) == 8 and set(certs) == {key(*c) for c in cases()}
    if args.generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
