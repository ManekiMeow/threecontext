"""Small Gram defect of a ten-by-ten sign matrix. See TT_SIGN_DESIGN.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

from four_cycle import verify

FULL = (1 << 10) - 1
DATA = Path(__file__).with_suffix(".json.gz")


def masks(n):
    for v in combinations(range(10), n):
        yield sum(1 << j for j in v)


FOUR = tuple(masks(4))
FIVE = tuple(i for i in masks(5) if not i & 1)


def initial(k, rows=(0,)):
    """First parity class, choosing columns in equal prefix classes."""
    if len(rows) == k:
        yield rows
        return
    for x in FOUR:
        if x < rows[-1] or any((x ^ b).bit_count() not in (4, 6) for b in rows):
            continue
        if any((x >> j) & 3 == 2 and all((b >> j) & 3 in (0, 3) for b in rows) for j in range(9)):
            continue
        yield from initial(k, rows + (x,))


def complete(rows, opts):
    if len(rows) == 10:
        yield rows
        return
    for i in range(len(opts) - 9 + len(rows)):
        x = opts[i]
        yield from complete(
            rows + (x,), [v for v in opts[i + 1 :] if (v ^ x).bit_count() in (4, 6)]
        )


def normal(k):
    for v in initial(k):
        rest = [x for x in FIVE if all((x & t).bit_count() == 2 for t in v[1:])]
        yield from complete(v, rest)


def transpose(r):
    return tuple(sum(1 << j for j, x in enumerate(r) if x >> i & 1) for i in range(10))


def canon(rows):
    """Output an actual permuted matrix. Only equality of outputs is needed."""

    def step(rem, cells, counts):
        if not rem:
            return ()
        group = [tuple((x & c).bit_count() for c in cells) for x in rem]
        best = max(group)
        row = 0
        for n, b in zip(counts, best):
            row = (row << n) + (((1 << b) - 1) << (n - b))

        def choices():
            for i, x in enumerate(rem):
                if group[i] == best:
                    new = tuple(m for c in cells for m in (x & c, c & ~x) if m)
                    yield step(rem[:i] + rem[i + 1 :], new, tuple(v.bit_count() for v in new))

        return (row,) + max(choices())

    parts = [0] * 11
    for j, c in enumerate(transpose(rows)):
        parts[c.bit_count()] |= 1 << j
    groups = tuple(x for x in parts if x)
    return step(rows, groups, tuple(x.bit_count() for x in groups))


def dephase(r, i, j):
    return tuple(y ^ FULL if y >> j & 1 else y for x in r for y in [x ^ r[i]])


def reps(k):
    seen = set()
    for r in normal(k):
        if canon(dephase(r, 0, 0)) not in seen:
            for i in range(10):
                for j in range(10):
                    seen.add(canon(dephase(r, i, j)))
            yield r


def inverse(r):
    rows = [
        [Fraction(1 - 2 * (x >> j & 1)) for j in range(10)] + [Fraction(i == j) for j in range(10)]
        for i, x in enumerate(r)
    ]
    for j in range(10):
        pivot = next((i for i in range(j, 10) if rows[i][j]), None)
        if pivot is None:
            return None
        rows[pivot], rows[j] = rows[j], rows[pivot]
        z = rows[j]
        rows[j] = [x / z[j] for x in z]
        for i in range(10):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j])]
    return [z[10:] for z in rows]


def columns(r):
    """Column switches up to row signs and permutations on either side."""
    seen = set()
    for t in range(0, FULL, 2):
        a = tuple(x ^ t for x in r)

        def fix(j):
            return canon(tuple(x ^ FULL if x >> j & 1 else x for x in a))

        if fix(0) not in seen:
            seen.update(fix(j) for j in range(10))
            yield t, a


def costs():
    # Lower bounds on 1000 times the deficit, rounded down.
    return (1000, 640, 151, 0, 0, 47, 181, 388, 658, 1000, 1000)


def possible(r):
    d = [x.bit_count() for x in r]
    return (
        sum(x <= 2 for x in d) <= 3
        and sum(x >= 6 for x in d) <= 3
        and sum(max(0, x - 5) for x in d) <= 4
        and sum(costs()[x] for x in d) <= 1000
    )


def orientations(r, top):
    from math import lcm

    inv = inverse(r)
    if inv is None:
        return
    den = lcm(*(x.denominator for row in inv for x in row))
    num = [[int(z * den) for z in row] for row in inv]
    for t, a in columns(r):
        score = [3 * sum((1 - 2 * (t >> j & 1)) * num[j][i] for j in range(10)) for i in range(10)]
        w = transpose(a)

        def build(i, z, e, beta, u, cost):
            if e > 47 or cost > 1000:
                return
            if i == 10:
                if e < 30 or beta < 5 * den:
                    return
                b = tuple(x ^ u for x in w)
                if any(not 1 <= x.bit_count() <= top for x in b):
                    return
                if max(x.bit_count() for x in z + b) > 5:
                    if not possible(z) or not possible(b):
                        return
                    if sum(x.bit_count() == 1 for x in z + b) > 1:
                        return
                yield z
                return
            for sign, x in enumerate((a[i], a[i] ^ FULL)):
                d = x.bit_count()
                if 1 <= d <= top:
                    yield from build(
                        i + 1,
                        z + (x,),
                        e + d,
                        beta + (1 - 2 * sign) * score[i],
                        u + (sign << i),
                        cost + (costs()[d] if top > 5 else 0),
                    )

        yield from build(0, (), 0, 0, 0, 0)


def cases(top):
    result = set()
    for k in (4, 5):
        for r in reps(k):
            for v in orientations(r, top):
                result.add(min(canon(v), canon(transpose(v))))
    return sorted(result)


def edges(r):
    return tuple(frozenset(i for i in range(10) if x >> i & 1) for x in r)


def pack(r, d):
    return [
        d[i][j] for i, j in combinations(range(20), 2) if not (i < 10 <= j and r[i] >> (j - 10) & 1)
    ]


def unpack(r, values):
    d = [[0] * 20 for _ in range(20)]
    v = iter(values)
    for i, j in combinations(range(20), 2):
        d[i][j] = d[j][i] = -20 if i < 10 <= j and r[i] >> (j - 10) & 1 else next(v)
    assert list(v) == []
    return d


def check(top, path, generate=False):
    if generate:
        sys.path.insert(0, str(DATA.parent.parent))
        from reflected_31 import propose

        data = {}
    else:
        data = json.loads(gzip.decompress(path.read_bytes()))
    stats = Counter()
    for r in cases(top):
        m = max(x.bit_count() for x in r + transpose(r))
        if top > 5 and m <= 5:
            continue
        w = edges(r)
        key = ",".join(map(str, r))
        if generate:
            data[key] = pack(r, propose(w))
        verify(w, unpack(r, data[key]))
        stats[m] += 1
    assert len(data) == sum(stats.values())
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    print(sum(stats.values()), "certificates by maximum degree", sorted(stats.items()), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O for exact verification")
    check(5, DATA, "--generate" in sys.argv)
    check(8, DATA.with_name("tt_sign_high.json.gz"), "--generate" in sys.argv)
