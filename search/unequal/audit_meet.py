"""Rebuild the possible second sixes and their grouped projection conditions."""

import gzip
import json
from collections import Counter
from itertools import combinations, product

import six_meet as proof
from audit_across import conditions
from audit_five import expand, unique

# Use individual events on all three sides. A is the eleven.
A, T, B = set(range(11)), set(range(11, 21)), set(range(21, 31))
X, C = 0, 1
D = [{2, 3}, {4, 5}, {6, 7}]
E = {8, 9, 10}
Y, U = [11, 12, 13], [21, 22, 23, 24]
R, W = T.difference(Y), B.difference(U)
STAR = U[3]


def placements():
    """Choose six of A, then test possible intersections of a triple with U."""
    counts = Counter()
    for chosen in combinations(A, 6):
        hit = set(chosen)
        d = [len(g & hit) for g in D]
        e = len(E & hit)
        companion = int(C in hit)
        if X in hit:
            # The source is in W. By SIX_RIM it cannot see all three E.
            if e < 3:
                counts[3, companion, tuple(sorted(d)), e] += 1
            continue
        # The source is in R. Its list in U is disjoint from N_B(hit).
        # b_* sees exactly E, hence is missed iff some E is seen.
        for n in range(4):
            for subset in combinations(U, n):
                if (STAR in subset) != (e == 0):
                    continue
                if STAR in subset and companion:  # J and K are disjoint.
                    continue
                # A contact with b_i excludes D_i and at least one member of E.
                if any(b in subset and (d[i] or E <= hit) for i, b in enumerate(U[:3])):
                    continue
                assert len(subset) <= 1
                pos = 2 if STAR in subset else len(subset)
                order = sorted(range(3), key=lambda i: (U[i] not in subset, d[i]))
                counts[pos, companion, tuple(d[i] for i in order), e] += 1
    return counts


def contacts(pos, companion, d, e, mode=None):
    """Specify individual edges, then check every product of two cells is constant."""

    def take(side, n):
        return set(sorted(side)[:n])

    a = set()
    if pos == 3:
        a.add(X)
    if companion:
        a.add(C)
    for group, n in zip([*D, E], [*d, e], strict=True):
        a |= take(group, n)
    assert len(a) == 6

    t = [{y} for y in Y]
    b = [{u} for u in U]
    cells = [{X}, {C}]
    for group in [*D, E]:
        cells.extend(g for g in (group & a, group - a) if g)
    if pos == 3:
        src = min(W)
        opposite = T
        triple = take(R, 3)
        t.extend([triple, R - triple])
        b.extend([{src}, W - {src}])
    else:
        src = min(R)
        opposite = B
        inside = [set(), {U[0]}, {STAR}][pos]
        outside = take(W, 3 - len(inside))
        triple = inside | outside
        t.extend([{src}, R - {src}])
        b.extend([outside, W - outside])
    assert len(triple) == 3
    assert [set.union(*parts) for parts in (t, cells, b)] == [T, A, B]

    table = [[None] * 31 for _ in range(31)]

    def set_pair(i, j, hit):
        assert table[i][j] in (None, int(hit))
        table[i][j] = table[j][i] = int(hit)

    def prescribe(i, side, neighbors):
        for j in side:
            set_pair(i, j, j in neighbors)

    for side in A, T, B:
        for i in side:
            prescribe(i, side, set())
    prescribe(X, T | B, set(Y) | W)
    prescribe(C, U, set())
    for i, y in enumerate(Y):
        prescribe(y, A | B, {X, C} | D[i] | (set(U) - {U[i]}))
        for v in D[i]:
            prescribe(v, U, {U[i]})
    prescribe(STAR, A, E)

    prescribe(src, opposite | A, triple | a)
    # Triangle freedom at src affects the product of its two lists only.
    for v, w in product(a, triple):
        set_pair(v, w, False)

    # Every b_i needs at least three A-neighbors.
    for u in U[:3]:
        available = {i for i in A if table[u][i] != 0}
        assert len(available) >= 3
        if len(available) == 3:
            prescribe(u, A, available)

    if pos == 3 and not companion and d == (1, 1, 2):
        # Members of J miss X,C and E. Count available A positions.
        for v in triple:
            left = A - {X, C} - E - a
            assert len(left) < 3
            set_pair(v, STAR, False)
    if mode is not None:
        assert (pos, companion, d, e) == (3, 1, (1, 1, 1), 1)
        J = [set(), take(triple, 1), take(R - triple, 1)][mode]
        t = [part for g in t for part in (g & J, g - J) if part]
        prescribe(STAR, T, set(Y) | J)
        for v in J:
            set_pair(v, C, False)
            for w in E:
                set_pair(v, w, False)
            available = {i for i in A if table[v][i] != 0}
            if v in triple:
                assert len(available) == 3
                prescribe(v, A, available)
                for i in available:
                    for w in B:
                        if table[i][w] == 1:
                            set_pair(v, w, False)
    parts = t + cells + b
    assert sorted(i for g in parts for i in g) == list(range(31))

    def entry(g, h):
        values = {table[i][j] for i, j in product(g, h)}
        assert len(values) == 1
        return values.pop()

    return list(map(len, parts)), [[entry(g, h) for h in parts] for g in parts]


def audit(data=None):
    """Compare every case. Supply an entire certificate dictionary to replay it."""
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    expected = placements()
    cases = list(proof.cases())
    assert proof.UNIFORM == (3, 1, (1, 1, 1), 1) and proof.UNIFORM in cases
    assert len(cases) == len(expected) and set(cases) == set(expected)
    assert len(set(map(proof.key, cases))) == len(cases)
    print(
        "labelled choices",
        sum(expected.values()),
        "cases by position",
        dict(sorted(Counter(case[0] for case in cases).items())),
        flush=True,
    )
    total = 0
    values = []
    marks = {proof.key(case): (case, None) for case in cases if case != proof.UNIFORM}
    # By SEVEN_LABELS there are no other choices for J up to permutations
    # within the two parts of R.
    marks.update({f"star{i}": (proof.UNIFORM, i) for i in range(3)})
    for name, model in proof.systems():
        case, mode = marks.pop(name)
        total += conditions(model, *contacts(*case, mode=mode), order=(10, 11, 10))
        if data is None:
            continue
        cert = data.pop(name)
        row = expand(model, cert)
        constant, coeff = residual(model, cert)
        assert row == [constant] + [coeff.get(i, 0) for i in range(1, len(row))]
        values.append(constant + 10 * sum(map(abs, row[1:])))
        assert values[-1] < 0
    assert not marks
    print(len(cases), "initial groupings,", total, "ordered column pairs")
    if data is not None:
        assert not data
        print(len(values), "certificates, largest upper bound", max(values))


if __name__ == "__main__":
    with gzip.open(proof.FILE, "rt") as f:
        audit(json.load(f, object_pairs_hook=unique))
