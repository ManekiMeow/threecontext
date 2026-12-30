"""Exact shared-triangle exclusions for the single-coset multiplier graphs.

Run python ks/multiplier_triples.py. Only standard Python is needed.
The text file gives integer tests on four local moment matrices. Each
line of integers encodes one test vector by three short recurrences.
The frequencies used to find the tests play no role in verification.
"""
from collections import Counter
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


def geometry(path):
    data = path if isinstance(path, dict) else json.loads(path.read_text())
    p, e = data["p"], data["e"]
    assert all(p % i for i in range(2, isqrt(p) + 1)) and (p - 1) % e == 0
    h = (p - 1) // e
    r = next(i for i in range(2, p) if len({pow(i, j, p) for j in range(p - 1)}) == p - 1)
    group = [pow(r, e * j, p) for j in range(h)]
    sets = {}
    for key, s in data["sets"].items():
        a, b = map(int, key)
        sets[a, b] = set(x % p for x in s)
        sets[b, a] = set(-x % p for x in s)
    dirs = {ab: [min(s) * x % p for x in group] for ab, s in sets.items()}
    for ab, s in sets.items():
        assert len(s) == h and set(dirs[ab]) == s and 0 not in s

    # For parts a < b < c, a triangle orbit has representative
    # (a,0), (b,min(S_ab)), (c,z). After averaging and scaling, the
    # real triple moments over these z sum to one for each a,b,c.
    variables = {}
    for a, b, c in combinations(range(4), 3):
        variables[a, b, c] = sorted(z for z in sets[a, c]
                                     if (z - min(sets[a, b])) % p in sets[b, c])
        assert variables[a, b, c]

    # List upper-triangular entries of each local matrix at (a,0).
    # All three corners of a triangle must use the SAME real moment.
    terms = []
    for a in range(4):
        neighbours = [(b, x) for b in range(4) if b != a for x in dirs[a, b]]
        entries = []
        for i, j in combinations(range(len(neighbours)), 2):
            b, x = neighbours[i]
            c, y = neighbours[j]
            if b == c or (y - x) % p not in sets[b, c]:
                continue
            (u, a0), (v, a1), (w, a2) = sorted([(a, 0), (b, x), (c, y)])
            scale = min(sets[u, v]) * pow((a1 - a0) % p, -1, p) % p
            z = (a2 - a0) * scale % p
            assert scale in group and z in variables[u, v, w]
            entries.append((i, j, (u, v, w, z)))
        terms.append(entries)
    return h, variables, terms


def expand(h, row):
    # Three vectors of length h in ascending order of neighbouring part.
    # This recurrence is just a lossless encoding of the integer tests.
    a, r, *seeds = row
    assert 0 <= a < 4 and len(seeds) == 6 and h >= 2
    vector = []
    for x, y in zip(seeds[::2], seeds[1::2]):
        block = [x, y]
        for _ in range(2, h):
            block.append(r * block[-1] // 10**12 - block[-2])
        vector.extend(block)
    return a, vector


def verify(path, rows):
    h, variables, terms = geometry(path)
    coeff = Counter()
    diagonal = 0
    for row in rows:
        a, vector = expand(h, row)
        diagonal += sum(x * x for x in vector)
        for i, j, key in terms[a]:
            coeff[key] += 2 * vector[i] * vector[j]

    # Sum of the integer quadratic forms is nonnegative. For each
    # triple of parts, sum w_z = 1 and |w_z| <= 1, so for any integer t
    # we have sum c_z w_z <= t + sum |c_z - t|.
    upper = diagonal
    for tri, zs in variables.items():
        values = sorted(coeff[tri + (z,)] for z in zs)
        t = values[(len(values) - 1) // 2]
        upper += t + sum(abs(x - t) for x in values)
    assert upper < 0
    label = path.stem if isinstance(path, Path) else f"p={path['p']}"
    print(f"{label}: {len(rows)} tests, upper bound {upper}")
    return upper


def check(directory):
    tests = {}
    for line in (directory / "multiplier_triples.txt").read_text().splitlines():
        if line.startswith(("p", "e")):
            name = line.strip()
            assert name not in tests
            tests[name] = []
        else:
            tests[name].append(list(map(int, line.split())))
    assert len(tests) == 13
    for name, rows in tests.items():
        verify(directory / f"cayley4_candidate_{name}.json", rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check(Path(__file__).parent)
