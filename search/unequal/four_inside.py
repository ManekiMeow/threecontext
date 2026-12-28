"""Four-column cover in C opposite a heavy three-by-three block between the tens."""

import gzip
import json
from itertools import permutations, combinations_with_replacement
from pathlib import Path
from three_by_three import HEAVY
from three_by_four_eleven import extend, propose, check


def permuted(occ, order):
    return tuple(sorted(sum(1 << j for i, j in enumerate(order) if h >> i & 1) for h in occ))


def pairs(ds, occ):
    autos = [
        p
        for p in permutations(range(3))
        if all(ds[j] == ds[permuted((j,), p)[0]] for j in range(8))
    ]
    for ss in sorted({permuted(occ, p) for p in permutations(range(3))}):
        if any(permuted(ss, o) < ss for o in autos):
            continue
        if any(
            not any((h >> i & 1) and not (t & h) for h in ss)
            for t, d in enumerate(ds)
            if d
            for i in range(3)
            if not (t >> i & 1)
        ):
            continue
        if any(not any(not (t & h) for t, d in enumerate(ds) if d) for h in ss):
            continue
        yield ss


def profile_key(ds, ss):
    return "".join(map(str, ds)) + "-" + "".join(map(str, ss))


SPLIT = {"12202003-1356", "12202003-3356", "22201003-3456"}


def cases():
    for key in sorted(HEAVY):
        ds = tuple(map(int, key))
        for occ in [(1, 3, 5, 6), (3, 3, 5, 6), (3, 5, 6, 7)]:
            for ss in pairs(ds, occ):
                name = profile_key(ds, ss)
                if name not in SPLIT:
                    yield name, ds, ss, ()
                    continue
                # High bit 8 distinguishes two occurrences with the same mask.
                # At most one side is split in each profile.
                d = (1,) + ds[1:] + (1,) if ds[0] == 2 else ds
                s = ss[1:] + (ss[0] + 8,) if ss[0] == ss[1] else ss
                choices = [
                    u
                    for u in range(1, 16)
                    if all(
                        any(u >> j & 1 and h >> i & 1 for j, h in enumerate(s)) for i in range(3)
                    )
                ]
                for pat in combinations_with_replacement(choices, ds[0]):
                    if 11 in s and pat[0] >> 3 & 1 and not pat[0] & 1:
                        continue
                    yield name + "-" + str(pat), d, s, pat


def gram(ds, ss, pat):
    D = [h for h, t in enumerate(ds) if t]
    C = sorted(set(ss))
    size, eq, pos = extend(ds, ss)

    def g(i, j):
        w = [0] * (size**2)
        w[i * size + j] += 1
        w[j * size + i] += 1
        return w

    pos.append(
        [a + b + c - d for a, b, c, d in zip(*(g(0, x) for x in (1, 4, 7, 10 + 3 * D.index(7))))]
    )
    for j, t in enumerate(D):
        if pat and t % 8 == 0:
            for ik, h in enumerate(C):
                a = (pat[t // 8] >> ik) & 1
                eq.append(g(10 + 3 * j + a, 10 + 3 * len(D) + 3 * ik + a))
            continue
        for i in range(3):
            if t >> i & 1:
                continue
            wit = [h for h in ss if h >> i & 1 and not t & h]
            if len(wit) == 1:
                eq.append(g(11 + 3 * j, 11 + 3 * len(D) + 3 * C.index(wit[0])))
    for k, h in enumerate(C):
        for i in range(3):
            if h >> i & 1:
                continue
            wit = [t for t in D if t >> i & 1 and not h & t]
            if len(wit) == 1 and ds[wit[0]] == 1:
                eq.append(g(11 + 3 * D.index(wit[0]), 11 + 3 * len(D) + 3 * k))
    return size, eq, pos


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    data = {} if generate else json.loads(gzip.decompress(path.read_bytes()))
    counts = [0, 0]
    for name, ds, ss, pat in cases():
        args = gram(ds, ss, pat)
        if generate:
            data[name] = propose(*args)
        check(*args, data[name])
        counts[bool(pat)] += 1
    print(counts)
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
