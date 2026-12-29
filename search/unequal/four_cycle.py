"""Small integer certificates for two tens of minimum mutual degree three.

Run with ordinary assertions, e.g. python3 -B -S four_cycle.py.
Use --generate with NumPy, SciPy and Clarabel to regenerate the witnesses.
"""

from itertools import combinations, combinations_with_replacement
from pathlib import Path
import gzip
import json
import sys


def wings(k, m):
    """High neighbors of the 10-k low vertices, modulo their permutations."""
    target = tuple(4 - (i < m) for i in range(k))
    elig = [frozenset(x) for size in range(4) for x in combinations(range(k), size)]
    for w in combinations_with_replacement(elig, 10 - k):
        if any(sum(i in s for s in w) != target[i] for i in range(k)):
            continue
        if any(len(x & y) > 1 for x, y in combinations(w, 2)):
            continue
        yield w


def complete(k, m, left, right):
    """Append the low rows after assigning the matching and the two wings."""
    high = [
        frozenset(([i] if i < m else []) + [k + j for j, s in enumerate(right) if i in s])
        for i in range(k)
    ]
    n = 10 - k
    cap = [3 - len(s) for s in right]

    def extend(i, rows):
        if i == n:
            if not any(cap):
                yield tuple(rows)
            return
        s = left[i]
        eligible = [j for j in range(n) if cap[j] > 0]
        for js in combinations(eligible, 3 - len(s)):
            row = s | frozenset(k + j for j in js)
            if any(len(old & row) > 1 for old in rows):
                continue
            # Among equal wing entries, prefer 1 to 0 in row-major order.
            if i and s == left[i - 1] and sorted(row) <= sorted(rows[-1]):
                continue
            if any(
                j
                and j - 1 not in js
                and right[j] == right[j - 1]
                and all(((j + k) in old) == ((j - 1 + k) in old) for old in rows)
                for j in js
            ):
                continue
            for j in js:
                cap[j] -= 1
            yield from extend(i + 1, rows + [row])
            for j in js:
                cap[j] += 1

    yield from extend(0, high)


def cases(k, m):
    for left, right in combinations_with_replacement(wings(k, m), 2):
        yield from complete(k, m, left, right)


def check_positive(matrix):
    """Positive leading pivots. Elimination uses positive integer scaling."""
    last = 1
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        out = []
        for r in matrix[1:]:
            row = []
            for x, y in zip(r[1:], matrix[0][1:]):
                q, rem = divmod(pivot * x - r[0] * y, last)
                assert rem == 0
                row.append(q)
            out.append(row)
        matrix = out
        last = pivot


def verify(rows, d):
    assert len(d) == 20 and all(len(r) == 20 for r in d)
    assert all(type(x) is int for r in d for x in r)
    assert all(d[i][j] == d[j][i] for i, j in combinations(range(20), 2))
    assert all(d[i][i] == 0 for i in range(20))
    assert all(d[i][j + 10] == -20 for i, row in enumerate(rows) for j in row)

    def test(basis):
        # A triple (i,j,s) represents the vector e_i + s e_j.
        check_positive(
            [
                [d[i][p] + a * d[j][p] + b * d[i][q] + a * b * d[j][q] for p, q, b in basis]
                for i, j, a in basis
            ]
        )

    test([(i, base, -1) for base in (0, 10) for i in range(base + 1, base + 10)])
    # Every closed right side V is the complement of a union of rows.
    right = {frozenset(range(10))}
    for row in rows:
        right |= {v - row for v in right}
    for v in right:
        u = [i for i, row in enumerate(rows) if row.isdisjoint(v)]
        if u and v:
            test([(i, u[0], -1) for i in u[1:]] + [(j + 10, u[0], 1) for j in v])


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    if generate:
        sys.path.insert(0, str(path.parent.parent))
        from reflected_31 import propose

        data = {}
    else:
        data = json.loads(gzip.decompress(path.read_bytes()))

    for k in (2, 3, 4):
        counts = []
        for m in range(k + 1):
            count = 0
            for rows in cases(k, m):
                key = f"{k},{m},{count}"
                if generate:
                    data[key] = propose(rows)
                verify(rows, data[key])
                count += 1
            counts.append(count)
        print(k, counts)
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
