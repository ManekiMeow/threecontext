"""Exact eleven-label parity obstruction. Run with standard Python and assertions on."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd
from pathlib import Path

ATOMS = tuple(sum(1 << j for j in t) for k in (3, 5) for t in combinations(range(11), k))


def compatible(a, b):
    """Can two different classes have nonzero product?"""
    return not (a & b) and (a.bit_count() == 3 or b.bit_count() == 3)


def signature(w):
    # For each of the eleven labels, record the positions where it occurs.
    return tuple(sorted(sum(((a >> j) & 1) << i for i, a in enumerate(w)) for j in range(11)))


@lru_cache(None)
def circular(m, s):
    # Real trace allows rotations and reversal of the positions.
    if m == 0:
        return (0, s)
    variants = []
    for j in range(m):
        for d in (-1, 1):
            order = tuple((j + d * i) % m for i in range(m))
            variants.append(
                tuple(sorted(sum(((a >> k) & 1) << i for i, k in enumerate(order)) for a in s))
            )
    return (m, min(variants))


def moment(w):
    if len(w) > 1:
        for i, a in enumerate(w):
            b = w[i - 1]
            if a == b:
                return moment(w[:i] + w[i + 1 :])
            if not compatible(a, b):
                return None
    return circular(len(w), signature(w))


def equations():
    # Insert 2 sum P_B + 4 sum Q_A = 7 I after an open word.
    paths = [()]
    for m in range(5):
        assert len(paths) == (1, 2, 3, 20, 196)[m]
        extensions = {}
        for w in paths:
            e = Counter()
            e[moment(w)] -= 7
            for a in ATOMS:
                v = w + (a,)
                e[moment(v)] += a.bit_count() - 1
                if m < 4 and (not w or compatible(w[-1], a)):
                    extensions.setdefault(signature(v), v)
            e.pop(None, None)
            yield e
        paths = list(extensions.values())


def gram(k):
    # The fixed class consists of the first k labels.
    root = (1 << k) - 1
    blocks = (root, 7 << k, 2047 ^ root ^ (7 << k))

    def shape(w):
        return tuple(tuple((a & t).bit_count() for t in blocks) for a in w)

    orbits = defaultdict(list)
    orbits[()].append(())
    for a in ATOMS:
        if compatible(root, a):
            orbits[shape((a,))].append((a,))
            for b in ATOMS:
                if compatible(a, b):
                    orbits[shape((a, b))].append((a, b))
    groups = [orbits[o] for o in sorted(orbits)]
    assert len(groups) == {3: 87, 5: 45}[k]
    for i, group in enumerate(groups):
        # The sum on the other side is constant across the first orbit.
        left = group[0][::-1] + (root,)
        for j in range(i + 1):
            e = Counter(moment(left + v) for v in groups[j])
            e.pop(None, None)
            if e:
                yield i, j, len(group) * (1 if i == j else 2), e


def tests(filename):
    # The singleton span implies 2 q >= d.
    yield Counter({moment((31,)): 2 * 462, moment(()): -1})
    vectors = defaultdict(list)
    for line in Path(filename).read_text().splitlines():
        k, *v = map(int, line.split())
        assert len(v) == {3: 87, 5: 45}[k]
        vectors[k].append(v)
    for k in (3, 5):
        out = [Counter() for v in vectors[k]]
        for i, j, factor, row in gram(k):
            for t, v in zip(out, vectors[k]):
                c = factor * v[i] * v[j]
                if c:
                    for m, n in row.items():
                        t[m] += c * n
        yield from out


def solve(rows):
    # Last column is the right hand side. Free variables are set to zero.
    a = [list(row) for row in rows]
    n = len(a[0]) - 1
    pivots = []
    for j in range(n):
        i = len(pivots)
        lead = next((h for h in range(i, len(a)) if a[h][j]), None)
        if lead is None:
            continue
        a[i], a[lead] = a[lead], a[i]
        pivots.append(j)
        for h in range(i + 1, len(a)):
            if a[h][j]:
                u, v = a[i][j], a[h][j]
                t = [u * z - v * w for z, w in zip(a[h], a[i])]
                g = gcd(*t)
                a[h] = [z // g for z in t] if g else t
    assert len(pivots) == len(a)
    x = [Fraction(0)] * n
    for row, j in zip(reversed(a), reversed(pivots)):
        x[j] = (Fraction(row[-1]) - sum(c * y for c, y in zip(row[:-1], x) if c)) / row[j]
    return x, pivots


def check(filename):
    eq = list(equations())
    pos = list(tests(filename))
    keys = sorted(set().union(*eq, *pos))
    assert len(keys) == 119
    mat = [[row[m] for row in eq + pos] + [-int(m == moment(()))] for m in keys]
    x, pivots = solve(mat)
    assert all(sum(c * y for c, y in zip(row[:-1], x) if c) == row[-1] for row in mat)
    assert min(x[len(eq) :]) > 0
    print(
        len(keys),
        "moments,",
        sum(j < len(eq) for j in pivots),
        "independent identities,",
        len(pos),
        "nonnegative tests",
    )
    print("A positive sum of tests equals -tr(I). Eleven labels are impossible.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check(Path(__file__).with_suffix(".txt"))
