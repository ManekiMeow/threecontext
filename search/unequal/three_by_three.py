"""One-sided tests for complete three-by-three blocks between tens."""

from itertools import combinations_with_replacement, permutations
from three_by_four import system, check, propose
from pathlib import Path
import gzip
import json

FILE = Path(__file__).with_suffix(".json.gz")


def profiles():
    for masks in combinations_with_replacement(range(7), 7):
        n = tuple(masks.count(i) for i in range(7)) + (3,)
        if any(
            all(((h >> i) ^ (h >> j)) & 1 == 0 for h in masks) for i in range(3) for j in range(i)
        ):
            continue

        def relabel(p):
            return tuple(n[sum(1 << p[j] for j in range(3) if h >> j & 1)] for h in range(8))

        if all(n >= relabel(p) for p in permutations(range(3))):
            yield n


def heavy(ds):
    size, eq, pos = system(ds)
    # First three events, against the last cell, which is the common triple.
    v = [(1 if i in (1, 4, 7) else -1 if i == size - 3 else 0) for i in range(size)]
    pos.append([x * (j == 0) + v[j] * (i == 0) for i, x in enumerate(v) for j in range(size)])
    return size, eq, pos


def key(ds):
    return "".join(map(str, ds))


HEAVY = {
    "32101003",
    "31111003",
    "23101003",
    "22201003",
    "22111003",
    "22101013",
    "21111103",
    "13201003",
    "12211003",
    "12202003",
    "12201103",
    "03202003",
    "02212003",
}


def run(generate=False):
    data = {} if generate else json.loads(gzip.decompress(FILE.read_bytes()))
    live = []
    all_profiles = set()
    first = 0
    for ds in profiles():
        all_profiles.add(key(ds))
        if generate:
            for test in (system, heavy):
                try:
                    data[key(ds)] = (test == heavy, propose(*test(ds)))
                    break
                except ValueError:
                    pass
        if key(ds) in data:
            use, coeffs = data[key(ds)]
            first += int(not use)
            check(*(heavy if use else system)(ds), coeffs)
        else:
            live.append(key(ds))
    if len(all_profiles) != 312 or set(data) - all_profiles or first < 253 or set(live) - HEAVY:
        raise ValueError("coverage")
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    print(first, "unconditional,", len(data) - first, "by mass order,", len(live), "left")


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
