"""Reconstruct the six-root restrictions on the existing minimum-three pool.

Run python3 -B -S check_six_profiles.py in search/unequal.
The ten-event and eleven-event sizes below are essential.
"""

from collections import defaultdict
from functools import cache
from itertools import combinations, permutations

# Actual neighbor lists in the six four-row types of SIX_INTO_ELEVEN.md.
FOUR_ROWS = (
    ("bcde", "acde", "abe", "abd"),
    ("bcde", "ade", "ace", "acd"),
    ("bcde", "ade", "ace", "abd"),
    ("cde", "bde", "ade", "abc"),
    ("cde", "bde", "bce", "acd"),
    ("cde", "bde", "ace", "abd"),
)


def relabel(rows, perm):
    return frozenset(frozenset(perm[j] for j in row) for row in rows)


@cache
def neighborhoods(b, t, k):
    """Expand actual positions, leaving only the names of the k rows free."""
    u = range(b - 6)
    if k == 4 and b == 11:
        allowed = set()
        for words in FOUR_ROWS:
            rows = tuple(tuple(ord(ch) - ord("a") for ch in w) for w in words)
            allowed.update(relabel(rows, p) for p in permutations(u))
        return allowed
    if k != 3:
        return set()

    # Each list has size 3 or 4. In a ten, two single-step inclusions
    # among the rows are impossible. In the eleven no such test is used.
    options = [frozenset(s) for j in (3, 4) for s in combinations(u, j)]
    allowed = set()
    for rows in combinations(options, k):
        if set.union(set(), *rows) != set(u):
            continue
        if t == 10 and sum(x < y or y < x for x, y in combinations(rows, 2)) > 1:
            continue
        allowed.add(frozenset(rows))
    return allowed


def labeled(p):
    """Make two individual lists in each context directly from the Venn counts."""
    sizes, dest, edge, cells = p
    roots = ((0, 0), (dest, int(dest == 0)))
    lists = [{i: set() for i in range(3)} for _ in roots]
    if edge:
        lists[0][dest].add(roots[1])
        lists[1][0].add(roots[0])
    for side, counts in enumerate(cells):
        pool = iter((side, j) for j in range(sizes[side]) if (side, j) not in roots)
        for group, n in zip(((0,), (1,), (0, 1)), counts, strict=True):
            for _ in range(n):
                y = next(pool)
                for i in group:
                    lists[i][side].add(y)
    return roots, lists


def six(row):
    targets = [i for i in row if len(row[i]) == 6]
    assert len(targets) <= 1
    return targets[0] if targets else None


def degree_tests(sizes, roots, lists):
    """No two sixes into tens. A repeated six from a ten needs two triples."""
    targets = [six(row) for row in lists]
    if None not in targets:
        if all(sizes[j] == 10 for j in targets):
            return False
        if (
            roots[0][0] == roots[1][0]
            and all(sizes[j] == 11 for j in targets)
            and (any(sum(map(len, row.values())) != 9 for row in lists))
        ):
            return False
    # Adjacent marks in opposite tens must leave one position uncovered.
    eleven = sizes.index(11)
    return not (
        all(i != eleven for i, _ in roots)
        and roots[1] in lists[0][roots[1][0]]
        and len(lists[0][eleven] | lists[1][eleven]) == 11
    )


def root_test(sizes, x, w, X, W):
    """Check w relative to x in physical contexts, with no view permutations."""
    b = six(X)
    if b is None:
        return True
    a = x[0]
    t = next(i for i in X if i != a and i != b)
    U = sorted({(b, j) for j in range(sizes[b])} - X[b])
    k = len(X[t])
    choices = neighborhoods(sizes[b], sizes[t], k)
    R = {i for i, z in enumerate(U) if z in W[b]}
    if w[0] == a:
        # Among X[t], w sees precisely the rows with no neighbor in R.
        shared = X[t] & W[t]
        return any(
            sum(row.isdisjoint(R) for row in rows) == len(shared) for rows in choices
        )
    if w[0] == b:
        if w in X[b]:
            return bool(choices)
        # When x starts in the eleven, the sole column seeing all three
        # can see only the three or four remaining rows E (SIX_COMMON).
        shared = X[t] & W[t]
        if sizes[a] == 11 and shared == X[t] and len(W[a]) > 4:
            return False
        pos = U.index(w)
        return any(sum(pos in row for row in rows) == len(shared) for rows in choices)
    if w in X[t]:
        assert len(R) == len(W[b])
        if sizes[a] == 11 and len(W[a]) > 4:
            return False
        return any(R in rows for rows in choices)

    # w is outside X[t]. Every L contained in R belongs to a row
    # adjacent to the whole set W[a] plus x by maximality.
    assert W[b] & X[b]
    forced = len(W[a] | {x})
    for rows in choices:
        complete = [L for L in rows if L <= R]
        if complete and forced > (4 if sizes[a] == 11 else 6):
            continue
        # In the eleven both such rows would have A-list W[a] plus x.
        # Equal lists in a single target are forbidden by merging.
        if sizes[a] == 11 and len(complete) >= 2:
            continue
        if (
            sizes[t] == 11
            and complete
            and (forced > 5 or forced == 5 and len(complete) > 1)
        ):
            continue
        if sizes[t] == 10:
            if sum(len(W[b]) - len(L) == 1 for L in complete) >= 2:
                continue
            if sizes[a] == 10:
                if len(complete) >= 3 and forced >= 4:
                    continue
                if len(complete) >= 2 and forced >= 5:
                    continue
        return True
    return False


def partner_test(sizes, x, w, X, W):
    """Count available positions in the eleven using partition 2-222."""
    a = x[0]
    b = six(X)
    if sizes[a] != 11 or b is None:
        return True
    t = next(i for i in X if i not in (a, b))
    Y = X[t]
    if w[0] == a:
        if Y <= W[t]:
            extra = len(W[t] - Y)
            omitted = len(X[b] - W[b])
            assert W[b] <= X[b]
            return omitted in (2, 3) and omitted >= extra + 1
        return True
    if w[0] == b:
        if w in X[b]:
            return True
        if Y <= W[t]:
            return len(W[a]) == 3
        # The two positions in D_i and at most two in E.
        e = len(W[a]) - 2
        return e <= 2
    if w in Y:
        return len(W[a]) == 2 + 2 and len(W[b]) == 4 - 1
    r = len(W[b] - X[b])
    if not r:
        return True
    # Without the star, at least one E is forbidden. With the star
    # neither x' nor E is available. Each hit b_i removes its pair.
    for star in (False, True):
        available = 3 - (r - int(star))
        if available < 0:
            continue
        if len(W[a]) <= 2 * available + (0 if star else 1 + 2):
            return True
    return False


def supported(pool):
    """An unordered degree label needs each kind of partner at both targets."""
    demands = {}
    seen = defaultdict(set)
    labels = {}
    for p in pool:
        roots, rows = labeled(p)
        marks = []
        for i, (home, _) in enumerate(roots):
            d = tuple(sorted((p[0][j], len(rows[i][j])) for j in rows[i] if j != home))
            label = (p[0][home], d)
            marks.append(label)
            demands[label] = {()} | {(pair, e) for pair in d for e in (False, True)}
            partner = roots[1 - i]
            side = partner[0]
            if side == home:
                key = ()
            else:
                key = ((p[0][side], len(rows[i][side])), partner in rows[i][side])
            seen[label].add(key)
        labels[p] = marks
    return {
        p for p, marks in labels.items() if all(seen[m] == demands[m] for m in marks)
    }


def check():
    import joint_six
    import six_profiles as model

    pool = joint_six.profiles()
    assert len(pool) == 4022
    selected = set()
    checked = set()
    passing = 0
    for p in sorted(pool):
        roots, rows = labeled(p)
        x, w = roots
        X, W = rows
        basic = degree_tests(p[0], roots, rows)
        assert basic == model.allowed_pair(p), p
        passing += basic
        for vertex, row in zip(roots, rows, strict=True):
            b = six(row)
            if b is None:
                continue
            a = vertex[0]
            t = next(i for i in row if i not in (a, b))
            checked.add((p[0][a], p[0][b], p[0][t], len(row[t])))
        left = root_test(p[0], x, w, X, W)
        right = root_test(p[0], w, x, W, X)
        assert left == model.at_first(p), p
        keep = basic and left and right
        assert keep == model.keep(p), p
        if keep:
            selected.add(p)
    for a, b, t, k in sorted(checked):
        expanded = set()
        u = range(b - 6)
        for masks in model.families(a, b, t, k):
            rows = tuple(tuple(i for i in u if mask & (1 << i)) for mask in masks)
            expanded.update(relabel(rows, p) for p in permutations(u))
        assert expanded == neighborhoods(b, t, k), (a, b, t, k)
    print("Expanded all", len(checked), "oriented list families")
    print("Input", len(pool), "degree and edge", passing)
    print("After local tests", len(selected))
    while True:
        valid = supported(selected)
        if valid == selected:
            break
        selected = valid
    assert selected == model.profiles()
    print("After partner checks", len(selected))
    final = set()
    for p in selected:
        (x, w), (X, W) = labeled(p)
        first = partner_test(p[0], x, w, X, W)
        second = partner_test(p[0], w, x, W, X)
        assert first == model.companion(p), p
        if first and second:
            final.add(p)
    print("With companion restrictions", len(final))
    while True:
        valid = supported(final)
        if valid == final:
            break
        final = valid
    assert final == model.current()
    print("Final partner checks", len(final))
    print("All decisions agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
