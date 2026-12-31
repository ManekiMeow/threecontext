"""Reconstruct the triple exclusions and the ten special refinements of SIX_TWINS.md."""

import gzip
import json
from itertools import combinations, product

import audit_six_roles as roles
import six_roles
import six_twins as proof
from audit_across import conditions, linear, normalize
from audit_five import expand, unique

# Independent labeling of the physical events.
T, A, B = set(range(10)), set(range(10, 20)), set(range(20, 31))
Y = {0, 1, 2}
R = T - Y
U = set(range(20, 25))
W = B - U
X, C, D = 10, 11, 12
PRIVATE = ({13}, {14, 15}, {16, 17})
E = {18, 19}
OMIT = ({20}, {21, 22}, {23, 24})


def splits():
    """Enumerate individual degrees of a marked companion and intersections for both."""
    remaining = set()
    for dt, db in product(range(3, 7), repeat=2):
        if dt == 3 or db == 6:
            continue  # Same list as x on one side.
        if dt == 6 and db != 3:
            continue  # SIX_ACROSS
        k, h = dt - 3, 6 - db
        if k == h == 1:
            continue  # ONE_STEP forbids the other comparison to x.
        if (k, h) == (2, 3):
            remaining.add((k, h))
            continue
        yield "single", k, h
    assert remaining == {(2, 3)}

    def overlaps(side, size):
        return {
            len(a & b) for a, b in combinations(map(set, combinations(side, size)), 2)
        }

    # The lists of the two companions differ in each context.
    for k, h in product(sorted(overlaps(R, 2)), sorted(overlaps(W, 3))):
        if k and not h:
            continue  # A shared T contact needs a W neighbor.
        yield "double", k, h


def parts(kind, k, h):
    """Choose actual marked sets, then take the cells of the induced partitions."""
    if kind == "single":
        K = [set(sorted(R)[:k])]
        H = [set(sorted(W)[:h])]
        return K, H, [K[0], R - K[0]], [H[0], W - H[0]]
    assert kind == "double"

    def make(side, size, common):
        events = sorted(side)
        a = set(events[:size])
        b = set(events[size - common : 2 * size - common])
        assert len(a & b) == common
        # Order the cells by which marked events see their members (T)
        # or miss their members (B).
        outside = side - (a | b)
        shared = a & b
        cells = [outside, a - b, b - a, shared]
        return [a, b], [g for g in cells if g]

    K, t = make(R, 2, k)
    H, w = make(W, 3, h)
    return K, H, t, w


def contacts(kind, k, h):
    K, H, t, w = parts(kind, k, h)
    t = [{y} for y in sorted(Y)] + t
    a = [{X}, {C}, {D}, *reversed(PRIVATE), E]
    b = [{u} for u in sorted(U)] + w
    entries = [[None] * 31 for _ in range(31)]

    def put(i, j, hit):
        assert entries[i][j] in (None, int(hit))
        entries[i][j] = entries[j][i] = int(hit)

    def prescribe(i, side, neighbors):
        for j in side:
            put(i, j, j in neighbors)

    for side in T, A, B:
        for i in side:
            prescribe(i, side, set())

    for y in sorted(Y):
        prescribe(y, A | B, {X, C, D} | PRIVATE[y] | (U - OMIT[y]))
        for v in PRIVATE[y]:
            # Must see a nonempty subset of the omitted set.
            if len(OMIT[y]) == 1:
                prescribe(v, U, OMIT[y])
            else:
                prescribe(v, U - OMIT[y], set())

    prescribe(X, T | B, Y | W)
    for v in (C, D):
        prescribe(v, U, set())
    for u in U:
        allowed = {i for i in A if entries[i][u] != 0}
        assert len(allowed) >= 3
        if len(allowed) == 3:
            prescribe(u, A, allowed)

    # Every active companion sees all of Y and marks its extra T-list
    # and its missing W-list. Intersect the resulting prohibitions.
    for i, marked, lost in zip((C, D)[: len(K)], K, H, strict=True):
        prescribe(i, R | W, marked | (W - lost))
        for r, v in product(marked, W - lost):
            put(r, v, False)
    # By maximality every marked r must see a W event, and every lost
    # v must see a marked r for the corresponding companion.
    for r in set.union(*K):
        allowed = {v for v in W if entries[r][v] != 0}
        assert allowed
        if len(allowed) == 1:
            put(r, next(iter(allowed)), True)
    for marked, lost in zip(K, H, strict=True):
        for v in lost:
            allowed = {r for r in marked if entries[r][v] != 0}
            assert allowed
            # The two-companion code only forces unique witnesses
            # on the T side, leaving these W-side contacts free.
            if len(allowed) == 1 and kind == "single":
                put(next(iter(allowed)), v, True)

    groups = t + a + b
    assert sorted(i for g in groups for i in g) == list(range(31))

    def entry(g, h):
        values = {entries[i][j] for i, j in product(g, h)}
        assert len(values) == 1
        return values.pop()

    return groups, [[entry(g, h) for h in groups] for g in groups]


def inspect(z, sizes, table, heavy=False):
    """Derive and remove the extra mass inequalities, then audit the grouped system."""
    if not heavy:
        return conditions(z, sizes, table, order=(10, 10, 11))

    def mass(i):
        representative = min(p[i] for p in z.autos)
        return {z.ids["p", representative]: 1}

    # Identify the common neighbors and x by their contact patterns.
    t, a, b = z.C
    common = [j for j in a if all(table[i][j] == 1 for i in Y)]
    assert sum(sizes[j] for j in common) == 3
    (x,) = [j for j in common if all(table[i][j] == 0 for i in t if i not in Y)]
    assert sizes[x] == 1 and sum(sizes[i] for i in b if table[i][x] == 1) == 6
    # Y is heavier because x has no private T-neighbor within the
    # three common neighbors. Each companion is comparable to x.
    rows = [linear([(1, mass(i)) for i in Y] + [(-1, mass(i)) for i in common])]
    for v in common:
        if v != x:
            m = sizes[v]
            rows.append(linear([(8 * m, {0: 1}), (-45 * m, mass(x)), (-45, mass(v))]))
    extra = set(normalize(rows))
    original = z.pos
    assert extra <= set(normalize(original))
    try:
        z.pos = [r for r in original if next(normalize([r])) not in extra]
        return conditions(z, sizes, table, order=(10, 10, 11))
    finally:
        z.pos = original


def expected():
    # The 179 original distributions are separately checked by audit_six_roles.
    earlier = {name for name, seq, co, op in six_roles.cases() if len(seq) == 3}
    assert len(earlier) == 26
    remaining = set()
    singles = {}
    high = []
    for j, seq in enumerate(six_roles.groups(3)):
        for i, (counts, _) in enumerate(six_roles.populations(seq)):
            key = six_roles.key(seq, counts)
            if key in earlier:
                continue
            hits = [roles.inds(m) for m, n in counts.items() for _ in range(n)]
            common = hits.count(Y)
            sums = [
                len(row) + sum(y in col for col in hits)
                for y, row in enumerate(roles.rows(seq))
            ]
            if common < 3 and max(sums) <= 8:
                remaining.add(key)
                high.append(sum(sums))
                continue
            if seq == (1, 6, 24) and counts == {7: 3, 4: 2, 2: 2, 1: 1, 0: 2}:
                for kind, k, h in splits():
                    head = "single" if kind == "single" else "twin"
                    groups, table = contacts(kind, k, h)
                    singles[f"{head}{k}{h}"] = (list(map(len, groups)), table, True)
                continue
            heavy = seq == (3, 5, 24) and counts == {7: 3, 4: 2, 2: 1, 1: 1, 0: 3}
            if heavy:
                assert common == 3
            singles[f"row{j}_{i:02}"] = (*roles.contacts(seq, counts), heavy)
    assert len(remaining) == 134 and max(high) == 23
    assert {six_roles.key(seq, co) for seq, co, _ in proof.remaining()} == remaining
    assert len(singles) == 28
    return singles


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = expected()
    with gzip.open(proof.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, z in proof.cases():
        checked += inspect(z, *cases.pop(name))
        cert = data.pop(name)
        row = expand(z, cert)
        c, v = residual(z, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))]
        values.append(c + 10 * sum(map(abs, row[1:])))
        assert values[-1] < 0, name
    assert not cases and not data
    print(
        len(values),
        "certificates,",
        checked,
        "ordered column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
