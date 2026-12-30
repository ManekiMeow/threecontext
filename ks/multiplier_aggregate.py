"""Exact fourth-moment certificates for the all-H multiplier graphs.

Only standard Python is needed. The compact certificate stores one
integer per orbit of oriented four-cycles, with signs reversed when
the endpoints and intermediate vertices exchange roles. All integer
tests below are independent of how those integers were obtained.
"""
from collections import Counter
import json
from math import isqrt
from pathlib import Path
import sys


def subgroup(p, e):
    assert all(p % k for k in range(2, isqrt(p) + 1)) and (p - 1) % e == 0
    H = {pow(x, e, p) for x in range(1, p)}
    assert p - 1 in H and len(H) * e == p - 1
    return H


def check_graph(path):
    data = json.loads(path.read_text())
    p, e = data["p"], data["e"]
    H = subgroup(p, e)
    assert set(data["sets"]) == {"01", "02", "03", "12", "13", "23"}
    assert all(set(s) == H for s in data["sets"].values())
    return p, e


def signed_orbits(p, e):
    """Integer labels shared between positions of all endpoint blocks.

    Each entry corresponds to the word (0,b,r,d) in the averaged
    fourth moments. Its trace is invariant under cyclic rotation,
    reversal followed by taking real parts, and the affine group.
    Normalize the first two consecutive labels to 0 and 1, and use
    the least remaining pair as the orbit key.
    """
    H = subgroup(p, e)
    inverses = {x: pow(x, -1, p) for x in H}
    labels = {}
    balance = Counter()

    def label(b, r, d):
        if b == d:
            return 0
        word = (0, b, r, d)
        keys = [[], []]
        for j, x in enumerate(word):
            for direction in (1, -1):
                y = word[(j + direction) % 4]
                scale = inverses[(y - x) % p]
                z = word[(j + 2) % 4]
                w = word[(j - direction) % 4]
                keys[j % 2].append(((z - x) * scale % p, (w - x) * scale % p))
        even, odd = map(min, keys)
        if even == odd:
            return 0
        key = min(even, odd)
        index = labels.setdefault(key, len(labels) + 1)
        sign = 1 if even < odd else -1
        balance[key] += sign
        return index * sign

    blocks = {}
    remaining = set(range(1, p))
    while remaining:
        r = min(remaining)
        remaining -= {r * x % p for x in H}
        middle = sorted(x for x in H if (x - r) % p in H)
        blocks[r] = [[label(b, r, d) for d in middle] for b in middle]
    assert len(blocks) == e and not any(balance.values())
    return blocks, len(labels)


def positive_definite(matrix):
    # Fraction-free symmetric elimination. Positive successive leading
    # determinants certify positive definiteness by Sylvester's criterion.
    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i))
    previous = 1
    for k in range(n):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k + 1, n):
            for j in range(i, n):
                num = pivot * matrix[i][j] - matrix[k][i] * matrix[k][j]
                matrix[i][j], remainder = divmod(num, previous)
                assert remainder == 0
        previous = pivot


def verify(p, e, coeff, scale=10**6, penalty=751000):
    blocks, count = signed_orbits(p, e)
    assert len(coeff) == count and scale > 0 and 4 * penalty > 3 * scale
    coeff = [0] + coeff
    for r, labels in blocks.items():
        n = len(labels)
        matrix = [[scale * int(i == j) - penalty * int(r == 1)
                   + (coeff[v] if v >= 0 else -coeff[-v])
                   for j, v in enumerate(row)] for i, row in enumerate(labels)]
        if r != 1 and n:
            # Compression onto the span of e_i - e_last, i < n-1.
            matrix = [[matrix[i][j] - matrix[i][-1] - matrix[-1][j] + matrix[-1][-1]
                       for j in range(n - 1)] for i in range(n - 1)]
        positive_definite(matrix)
    print(f"p={p}, e={e}: {count} coefficients, {len(blocks)} PSD checks, "
          f"upper bound {3 * scale - 4 * penalty}")


def load(path):
    certificates = {}
    for line in path.read_text().splitlines():
        p, e, *coeff = map(int, line.split())
        assert (p, e) not in certificates
        certificates[p, e] = coeff
    return certificates


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    root = Path(__file__).parent
    cert = load(root / "multiplier_aggregate.txt")
    if len(sys.argv) > 1:
        for arg in sys.argv[1:]:
            p, e = check_graph(Path(arg))
            verify(p, e, cert[p, e])
    else:
        for (p, e), coeff in sorted(cert.items()):
            verify(p, e, coeff)
