"""A four-event cover on either side of a complete 3-by-3 block."""

import gzip
import json
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
from four_inside import pairs, profile_key, permuted, gram, check, propose
from three_by_three import FILE, profiles, key


def covers():
    for occ in combinations_with_replacement(range(1, 8), 4):
        L = [{j for j, h in enumerate(occ) if h >> i & 1} for i in range(3)]
        if not all(L) or any(len(a | b) < 3 or a == b for a, b in combinations(L, 2)):
            continue
        a, b, c = sorted(map(len, L))
        if a == 1 and b < 3 or c == 2:
            continue
        if all(occ <= permuted(occ, p) for p in permutations(range(3))):
            yield occ


def all_pairs():
    first = json.loads(gzip.decompress(FILE.read_bytes()))
    for ds in profiles():
        if key(ds) in first and not first[key(ds)][0]:
            continue
        for occ in covers():
            for ss in pairs(ds, occ):
                if any(
                    not any((t >> i & 1) and not (t & h) for t, d in enumerate(ds) if d)
                    for h in ss
                    for i in range(3)
                    if not (h >> i & 1)
                ):
                    continue
                yield profile_key(ds, ss), ds, ss


LIVE = set(
    """
02212003-3456
03202003-2356
03202003-3566
12201103-2356
12202003-1356
12202003-3356
12211003-3456
13201003-3456
13201003-3566
22101013-1356
22111003-3456
22201003-1356
22201003-3456
22201003-3556
23101003-3566
31111003-3456
32101003-2356
32101003-3566
""".split()
)


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    data = {} if generate else json.loads(gzip.decompress(path.read_bytes()))
    tested = 0
    survivors = set()
    for name, ds, ss in all_pairs():
        if name in LIVE:
            assert all(ds[i] for i in (1, 2, 4))
            assert sorted(sum((h >> i) & 1 for h in ss) for i in range(3)) in ([2, 2, 3], [2, 3, 3])
            survivors.add(name)
            continue
        size, eq, pos = gram(ds, ss, ())
        pos.pop()  # Remove the mass-order condition.
        if generate:
            data[name] = propose(size, eq, pos)
        check(size, eq, pos, data[name])
        tested += 1
    assert survivors == LIVE
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    print(tested, len(survivors))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
