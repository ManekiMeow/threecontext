"""Reconstruct the maximum-four pair domain before loading any model code.
From search/unequal run python3 -B -S check_low_profiles.py.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product


def room(free, common, side):
    # The common events see distinct lists of size at least two
    # inside 'free'. Strict expansion applies to that zero rectangle.
    return not common or (free >= 2 + int(common > 1) and free + side - common >= 11)


def profiles():
    out = set()
    for order in sorted(set(permutations((10, 10, 11)))):
        _a, b, c = order
        for i, j, k, l in product((2, 3, 4), repeat=4):
            # Marks on opposite sides have positive intersection on C
            # exactly when nonadjacent. All i,k already positive.
            for n in range(min(j, l) + 1):
                edge = n == 0
                C = (j - n, l - n, n)
                out.add((order, 1, edge, ((0, k - edge, 0), (i - edge, 0, 0), C)))

                # For marks in A, equal lists are impossible in each target.
                if n == j == l:
                    continue
                for m in range(min(i, k) + 1):
                    if m == i == k:
                        continue
                    if (i == m) != (l == n) or (k == m) != (j == n):
                        continue
                    if room(b - i - k + m, n, c) and room(c - j - l + n, m, b):
                        out.add((order, 0, False, ((0, 0, 0), (i - m, k - m, m), C)))
    return out


def marks(profile):
    o, target, edge, n = profile
    home = (0, target)
    for h in range(2):
        order = [home[h]] + [i for i in range(3) if i != home[h]]
        sizes = tuple(o[j] for j in order)
        degrees = tuple(
            n[j][h] + n[j][2] + int(edge and j == home[1 - h]) for j in order[1:]
        )
        yield sizes, degrees


@cache
def sector(o, d):
    # At a positive minimum of sum(1/mass), free masses are equal.
    # Three sectors and endpoints on 1/9 Z imply an optimum on 1/54 Z.
    ranges = [range(max(1, 6 * (k + 9 - n)), 6 * k + 1) for k, n in zip(d, o[1:])]
    return max(
        Q(10 * i * j * (54 - i - j), 54 * (i * j + (i + j) * (54 - i - j)))
        for i, j in product(*ranges)
        if i + j < 54
    )


CAP = {2: Q(22090, 23425), 3: Q(71, 64), 4: Q(10, 9)}


def upper(o, d):
    return min(CAP[min(d)], sector(o, d))


@cache
def lists(seen, compulsory, miss, count):
    # Direct subsets of available indexed positions, including repeated masks.
    available = Q(0)
    for k in (4, 3, 2):
        for subset in combinations(seen, k - compulsory):
            union = 0
            for b in subset:
                union |= b
            if (union & miss) != miss:
                continue
            available += CAP[k]
            count -= 1
            if not count:
                return available
    return -1


def cells(profile):
    o, dest, edge, n = profile
    home = (0, dest)
    for x, size in enumerate(o):
        for bits, count in enumerate((size - home.count(x) - sum(n[x]), *n[x])):
            if not count:
                continue
            for y in range(3):
                if x == y:
                    continue
                mandatory = sum(k == y and bits >> j & 1 for j, k in enumerate(home))
                masks = (o[y] - home.count(y) - sum(n[y]), *n[y])
                available = tuple(
                    t for t, m in enumerate(masks) if not t & bits for _ in range(m)
                )
                miss = sum(
                    1 << j
                    for j, k in enumerate(home)
                    if k != x and k != y and not bits >> j & 1
                )
                if edge and mandatory:
                    miss = 0
                yield x, bits, count, y, mandatory, available, miss


def allowed(p):
    """Count the coverage demands of both marks using their individual lists."""
    sizes, dest, edge, n = p
    first, second = marks(p)
    if dest:
        h = n[2][2]
        for ((_, b, c), (i, j)), (_, (_, l)) in [(first, second), (second, first)]:
            # b-i positions need witnesses, the partner needs h if included.
            if b - i + max(0, h - 1) > 4 * j:
                return False
            if c - j > 4 * (i - int(edge)) + (l if edge else 0):
                return False
    else:
        for i, j in [(1, 2), (2, 1)]:
            available = sizes[j] - sum(n[j])
            shared = n[i][2]
            # Try each count reached from the common positions.
            for k in range(min(available, 4 * shared) + 1):
                rest = available - k
                if all(rest + max(n[j][1 - t], n[i][t]) <= 4 * n[i][t] for t in (0, 1)):
                    break
            else:
                return False
    return True


def check():
    domain = profiles()
    import joint_counts
    import joint_low
    import joint_screen

    assert domain == joint_screen.screened(2, 4)
    compact = {p for p in domain if allowed(p)}
    assert len(compact) == 2145 and compact == joint_low.domain()
    print(len(compact), "profiles after maximality test")
    import joint_two_x

    eleven = {p for p in compact if all(o[0] == 11 or 2 not in d for o, d in marks(p))}
    assert eleven == joint_two_x.profiles()
    counts = Counter(t + int(e) for _, t, e, _ in eleven)
    assert counts == {0: 851, 1: 248, 2: 84}
    print(len(eleven), "profiles with twos only in the eleven", counts)

    def supplies(p):
        for x, bits, count, y, mandatory, available, miss in cells(p):
            lo = (3 if p[0][x] == 10 else 2) - mandatory
            total = 0
            for k in range(lo, 5 - mandatory):
                for sub in combinations(available, k):
                    covered = 0
                    for mask in sub:
                        covered |= mask
                    if covered & miss == miss:
                        total += 1
                        if total == count:
                            break
                if total == count:
                    break
            if total < count:
                return False
        return True

    balanced = {p for p in eleven if supplies(p)}
    assert len(balanced) == 1133 and balanced == joint_two_x.reduced()
    print(len(balanced), "profiles after source-specific list check")
    seen = Counter()
    degrees = set()
    for p in sorted(domain):
        assert tuple(marks(p)) == tuple(joint_screen.marks(p))
        degrees.update(marks(p))
        bound = {}
        for x, m, n, y, r, S, w in cells(p):
            lo = lists(S, r, w, n)
            hi = lists(S, r, 0, n)
            assert hi == joint_counts.budget(p[0][x], n, r, len(S), 2, 4)
            assert 0 < lo <= hi
            seen["cell-targets"] += 1
            if lo < hi:
                seen["witness improves"] += 1
            bound[x, m, n] = min(lo, bound.get((x, m, n), lo))
        assert set(bound) == set(joint_screen.groups(p))
        for (x, m, n), lo in bound.items():
            assert lo == joint_screen.budget(p, x, m, n, 2, 4)
            seen["cells"] += 1
            if lo < Q(10 * n, 9):
                seen["below trivial"] += 1
    for o, d in sorted(degrees):
        assert min(d) >= 2 and max(d) <= 4
        assert joint_screen.cap(o[1:], d) == sector(o, d)
        assert joint_screen.upper(o, d) == upper(o, d)
    print("Domain", len(domain), Counter(t + int(e) for _, t, e, _ in domain))
    print(
        "Degree labels",
        len(degrees),
        "cap distribution",
        Counter(upper(o, d) for o, d in degrees),
    )
    print(dict(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
