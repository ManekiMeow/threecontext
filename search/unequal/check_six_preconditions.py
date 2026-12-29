"""Independent precondition checks for joint_six.py. No solver or assembly.
From search/unequal run PYTHONPATH=$PWD python3 -B -S <script>
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product

import check_high_profiles as direct


@cache
def sector(o, d):
    # Piecewise convex water filling. At a positive minimum of sum(1/mass)
    # either pinned to an interval endpoint in 1/9 Z or all free entries equal.
    # Three sectors imply 1/54 Z contains a minimizer.
    _a, b, c = o
    valid = [range(max(1, 6 * (k + 9 - n)), min(54, 6 * k) + 1) for k, n in zip(d, (b, c))]
    S = max(
        Q(10 * i * j * (54 - i - j), 54 * (i * j + (i + j) * (54 - i - j)))
        for i, j in product(*valid)
        if i + j < 54
    )
    return S


@cache
def upper(o, d):
    a, b, c = o
    i, j = d
    xy = [(b, i, c, j), (c, j, b, i)]
    bounds = [sector(o, d)]
    if min(d) == 3:
        bounds.append(Q(71, 64))
    for target, deg, middle, h in xy:
        m = target - deg
        assert m >= 4
        if a == 10 and target == 10 and deg == 6:
            bounds.append(Q(91, 100))
        if middle == 10 and m in (4, 5):
            bounds.append(Q(22, 25) if m == 4 else Q(1013, 1000) if h == 4 else Q(132, 125))
    return min(bounds)


def ndegs(p):
    o, t, edge, n = p
    for j, x in enumerate((0, t)):
        d = tuple(edge * int(y == (0, t)[1 - j]) + n[y][j] + n[y][2] for y in range(3) if y != x)
        yield ((o[x],) + o[:x] + o[x + 1 :], d)


@cache
def lists(seen, compulsory, miss, count):
    # Explicit masks of all allowed lists of 3-6 *distinct* positions.
    # A position is tagged by the marked events it sees. Compulsory
    # positions first. Verify both marked triangle and nonedge rules.
    # Only the availability of 'count' degree >=4 and the shortfall
    # that must have degree 3 affect this cap.
    n = high = 0
    for k in (6, 5, 4, 3):
        for subset in combinations(seen, k - compulsory):
            union = 0
            for b in subset:
                union |= b
            if (union & miss) != miss:
                continue
            n += 1
            if n == count:
                return Q(10 * count, 9) if k >= 4 else Q(10 * high, 9) + Q(71 * (count - high), 64)
        if k == 4:
            high = n
    return -1


def cells(p):
    o, t, edge, n = p
    marked = (0, t)
    for x, size in enumerate(o):
        for bits, count in enumerate((size - marked.count(x) - sum(n[x]), *n[x])):
            if not count:
                continue
            for y in range(3):
                if x == y:
                    continue
                required = sum(k == y and bits >> j & 1 for j, k in enumerate(marked))
                available = tuple(
                    tag
                    for tag, m in enumerate((o[y] - marked.count(y) - sum(n[y]), *n[y]))
                    if not tag & bits
                    for _ in range(m)
                )
                miss = sum(
                    1 << j for j, k in enumerate(marked) if k != x and k != y and not bits >> j & 1
                )
                if edge and required:
                    miss = 0
                yield x, bits, count, y, required, available, miss


def check():
    raw = direct.profiles(upper=6)
    remove = {p for p in raw if all(o[0] == 11 and max(d) == 6 for o, d in ndegs(p))}
    assert len(raw) == 4030 and len(remove) == 8
    profiles = raw - remove
    import joint_counts
    import joint_screen
    import joint_six

    assert profiles == joint_six.profiles()
    count = Counter()
    degrees = set()
    for p in sorted(profiles):
        assert tuple(ndegs(p)) == tuple(joint_screen.marks(p))
        degrees.update(ndegs(p))
        bound = {}
        for x, m, n, y, r, S, w in cells(p):
            lo = lists(S, r, w, n)
            hi = lists(S, r, 0, n)
            assert hi == joint_counts.budget(p[0][x], n, r, len(S), 3, 6)
            assert 0 < lo <= hi
            count["cell-targets"] += 1
            if lo < hi:
                count["witness improves"] += 1
            bound[x, m, n] = min(lo, bound.get((x, m, n), lo))
        assert set(bound) == set(joint_screen.groups(p))
        for (x, m, n), lo in bound.items():
            assert lo == joint_screen.budget(p, x, m, n, 3, 6)
            count["cells"] += 1
            if lo < Q(10 * n, 9):
                count["below trivial"] += 1
    for o, d in sorted(degrees):
        assert min(d) >= 3 and max(d) <= 6 and sum(o[1:]) - sum(d) >= 11
        assert joint_screen.cap(o[1:], d) == sector(o, d)
        assert joint_screen.upper(o, d) == upper(o, d)
    print("Domain", len(profiles), "ordered degree classes", len(degrees))
    print("Cap distribution", Counter(upper(o, d) for o, d in degrees))
    print(dict(count))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
