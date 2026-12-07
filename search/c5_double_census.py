"""Audit and refine the complete C5-double block-count census.

Input: stdout of c5_double_census.cpp. Output: a deterministic JSON report and
the full list of unresolved canonical quotients. No floating point arithmetic
or SDP is used. Passing the filters is not a realizability claim.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path

from event30_orbit_degree import relaxed_event_upper

PAIRS = tuple((a, b) for a in range(6) for b in range(a+1, 6) if a//2 != b//2)
ORDERS = tuple(tuple(2*p[k]+(i ^ s[k]) for k in range(3) for i in range(2))
               for p in itertools.permutations(range(3)) for s in itertools.product(range(2), repeat=3))
INDEX = {p: i for i, p in enumerate(PAIRS)}
PERMS = tuple(tuple(INDEX[tuple(sorted((o[a], o[b])))] for a, b in PAIRS) for o in ORDERS)


def matrix(key):
    q = [[0]*6 for _ in range(6)]
    for (a, b), v in zip(PAIRS, key):
        q[a][b] = q[b][a] = v
    return q


def images(key):
    return {tuple(key[i] for i in p) for p in PERMS}


def harmonic(a, b):
    c = 1-a-b
    if min(a, b, c) <= 0:
        return F(0)
    return a*b*c/(a*b+a*c+b*c)


@lru_cache(maxsize=200000)
def closed_max(a, A, b, B):
    """Closed rectangles, including constant neighbourhood masses."""
    if a > A or b > B or a+b >= 1:
        return F(0)
    values = [F(0)]
    if a <= F(1, 3) <= A and b <= F(1, 3) <= B:
        values.append(F(1, 9))
    for x in (a, A):
        high = min(B, 1-x)
        if b <= high:
            values.append(harmonic(x, min(high, max(b, (1-x)/2))))
    for y in (b, B):
        high = min(A, 1-y)
        if a <= high:
            values.append(harmonic(min(high, max(a, (1-y)/2)), y))
    return max(values)


def propagate(q, rounds):
    upper = [F(1, 9)]*6
    for step in range(1, rounds+1):
        new = []
        for i in range(6):
            intervals = []
            for k in range(3):
                if i//2 == k:
                    continue
                j, l = 2*k, 2*k+1
                # x_j+x_l=1/5; both bounds remain valid after Gram averaging.
                lo, hi = F(1, 5)-upper[l], upper[j]
                slope, offset = q[i][j]-q[i][l], F(q[i][l], 5)
                endpoints = (offset+slope*lo, offset+slope*hi)
                intervals.extend((min(endpoints), max(endpoints)))
            bound = closed_max(*intervals)
            # Fixed rational grid prevents denominator growth; round upward.
            value = bound*1000000
            rounded = F(-(-value.numerator//value.denominator), 1000000)
            new.append(min(upper[i], rounded))
        # Orbit probabilities are strictly >4/45. Other updated bounds are
        # only non-strict: equality of a context sum alone is NOT rejected.
        if min(new) <= F(4, 45) or any(new[2*k]+new[2*k+1] < F(1, 5) for k in range(3)):
            return step
        if new == upper:
            return None
        upper = new
    return None


def check_key(key):
    assert len(key) == 12 and all(0 <= x <= 5 for x in key)
    q = matrix(key)
    degrees = [[sum(q[i][2*k:2*k+2]) for k in range(3) if k != i//2] for i in range(6)]
    bounds = [relaxed_event_upper(*d) for d in degrees]
    assert all(5*b > F(4, 9) for b in bounds)
    assert all(5*sum(bounds[2*k:2*k+2]) > 1 for k in range(3))
    regular = {}
    for a, b in itertools.combinations(range(3), 2):
        r = [[q[2*a+i][2*b+j] for j in range(2)] for i in range(2)]
        assert (r[0][0] and r[1][1]) or (r[0][1] and r[1][0])
        ds = [sum(row) for row in r]+[sum(row[j] for row in r) for j in range(2)]
        assert min(ds) >= 1 and max(ds) <= 6
        regular[a, b] = ds[0] if len(set(ds)) == 1 else None
    for a in range(3):
        ds = [regular[tuple(sorted((a, b)))] for b in range(3) if b != a]
        assert None in ds or tuple(ds) in ((3, 3), (3, 4), (4, 3))
    triangles = [(q[a][b], q[b][c], q[a][c]) for a in range(2)
                 for b in range(2, 4) for c in range(4, 6)]
    assert any(min(t) > 0 for t in triangles)
    assert all(min(t) == 0 or sum(t) <= 6 for t in triangles)
    orbit = images(key)
    assert key == min(orbit)
    return q, len(orbit)


def sumset_control():
    """Independent finite check of the sumset inequality for all 32^3 masks."""
    sets = [{i for i in range(5) if m >> i & 1} for m in range(32)]
    for a, b, c in itertools.product(sets, repeat=3):
        if a and b and c and not {(x+y) % 5 for x in a for y in b} & c:
            assert len(a)+len(b)+len(c) <= 6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--counts', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--rounds', type=int, default=10)
    args = parser.parse_args()
    sumset_control()
    raw = args.input.read_bytes()
    keys = sorted(tuple(map(int, line)) for line in raw.decode().splitlines())
    assert len(keys) == len(set(keys))
    counts = json.loads(args.counts.read_text())
    assert len(keys) == counts['classes']
    orbit_total, rejected, remaining = 0, Counter(), []
    for index, key in enumerate(keys):
        q, size = check_key(key)
        orbit_total += size
        result = propagate(q, args.rounds)
        if result is None:
            remaining.append(''.join(map(str, key)))
        else:
            rejected[result] += 1
        if (index+1) % 10000 == 0:
            print(json.dumps({'audited': index+1, 'unresolved': len(remaining)}), flush=True)
    assert orbit_total == counts['after_quotient_triangle']
    report = {'scope': 'complete necessary block-count census; cyclic shifts and realizability unresolved',
              'counts': counts, 'input_sha256': hashlib.sha256(raw).hexdigest(),
              'labelled_orbit_sum': orbit_total, 'probability_rounds': args.rounds,
              'probability_excluded': sum(rejected.values()), 'excluded_by_round': dict(sorted(rejected.items())),
              'unresolved_count': len(remaining), 'unresolved': remaining}
    args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'unresolved'}, indent=2))


if __name__ == '__main__':
    main()
