"""Independently project the 98 distributions and replay SIX_OVERLAP.md."""

import gzip
import json
from collections import defaultdict
from itertools import combinations, permutations, product

import six_overlap as proof
from audit_across import conditions, linear, normalize
from audit_five import expand, unique
from six_triples import remaining


def project():
    """Name all five old positions by their order among four common and one private."""
    out = defaultdict(set)
    for seq, counts, allowed in remaining():
        missing = [{a for a in range(5) if mask & (1 << a)} for mask in seq]
        for order in permutations(range(5)):
            private = order[4]
            first, second = {private, order[0]}, {private, order[1]}
            if first not in missing or second not in missing:
                continue
            j, k = missing.index(first), missing.index(second)
            # The other root's list in this U consists of the private position alone.
            role = (1 << j) | (1 << k)
            if role not in counts or (1 << private) not in allowed[role]:
                continue
            last = next(i for i in range(3) if i not in (j, k))
            assert private not in missing[last]
            key = tuple(i for i, a in enumerate(order[:4]) if a in missing[last])
            a, b = set(), set()
            for r, count in counts.items():
                group = {(r, h) for h in range(count)}
                if r & (1 << j):
                    a.update(group)
                if r & (1 << k):
                    b.update(group)
            out[key].add((len(a & b), len(a - b), len(b - a), 10 - len(a | b)))
    return dict(out)


def canonical(pair, tup):
    """Relabel the two roots and all four positions preserving the shared omissions."""
    n, x, y, e = tup
    images = []
    for cols in permutations(range(4)):
        if set(cols[:2]) != {0, 1}:
            continue
        moved = tuple(tuple(sorted(cols[k] for k in miss)) for miss in pair)
        pops = (n, (x, y)[cols[0]], (x, y)[cols[1]], e)
        images.extend([(moved, pops), (moved[::-1], pops)])
    return min(images)


def reference_cases():
    """Map all 15 root pairs to exchange-reduced common/private counts."""
    options = project()
    masks = {
        tuple(i for i in range(4) if s & (1 << i))
        for s in range(16)
        if s in (4, 8) or s.bit_count() == 2
    }
    assert set(options) == masks
    expected = defaultdict(set)
    for pair in product(masks, repeat=2):
        for tup in options[pair[0]] & options[pair[1]]:
            p, v = canonical(pair, tup)
            expected[p].add(v)
    assert len(expected) == 15
    return dict(expected)


def inspect(z, pair, tup=None, level=None):
    """Check either grouping. A split uses (both, only y0, only y1, neither)."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    A = set(range(10))
    T = set(range(10, 20))
    B = set(range(20, 31))
    X = {0, 1}
    Y = {10, 11}
    common = {20, 21, 22, 23}
    shared_lists = [common - {20 + i} for i in range(2)]
    table = [[None] * 31 for _ in range(31)]

    def put(a, b, value):
        assert table[a][b] in (None, int(value))
        table[a][b] = table[b][a] = int(value)

    def prescribe(a, side, hits):
        assert hits <= side
        for b in side:
            put(a, b, b in hits)

    for side in A, T, B:
        for a in side:
            prescribe(a, side, set())

    # Root i misses U_i. Its private T-neighbor sees the private point
    # of U_i and all four common positions except those in pair[i].
    assert len(pair) == 2
    for i, omitted in enumerate(pair):
        U = common | {24 + i}
        missed = {20 + j for j in omitted}
        assert missed <= common and len(missed) == len(omitted) in (1, 2)
        assert len(missed) == 2 or missed.isdisjoint({20, 21})
        prescribe(i, T, Y | {12 + i})
        prescribe(i, B, B - U)
        prescribe(10 + i, B, shared_lists[i])
        prescribe(12 + i, B, U - missed)

    parts = [{0}, {1}]
    if tup is None:
        parts.append(A - X)
    else:
        n, x, y, e = tup
        assert n + x + y + e == 10 and n >= 2 and min(x, y, e) >= 0
        # The two roots are already counted among the n common rows.
        cursor = 2
        for seen, size in [(set(), e), ({10}, x), ({11}, y), (Y, n - 2)]:
            if not size:
                continue
            group = set(range(cursor, cursor + size))
            parts.append(group)
            cursor += size
            # A row sees y_i iff its common-position list avoids N_B(y_i).
            # Try all subsets of the four positions and retain exactly the
            # entries on which every compatible subset agrees.
            possible = []
            for k in range(5):
                for P in combinations(common, k):
                    hits = {
                        10 + i for i, L in enumerate(shared_lists) if L.isdisjoint(P)
                    }
                    if hits == seen:
                        possible.append(set(P))
            assert possible
            for a in group:
                prescribe(a, Y, seen)
                for b in common:
                    values = {b in P for P in possible}
                    if len(values) == 1:
                        put(a, b, values.pop())
        assert cursor == 10

    both_case = isinstance(level, tuple) and level[0] == "both"
    if both_case:
        assert tup == (2, 2, 2, 4) and pair == ((2, 3), (2, 3))
        h = level[1]
        neither = parts.pop(2)
        left = set(sorted(neither)[:2])
        right = set(sorted(neither)[2 - h : 4 - h])
        cells = [neither - (left | right), left - right, right - left, left & right]
        parts[2:2] = [cell for cell in cells if cell]
        for j, K in enumerate([left, right]):
            prescribe(12 + j, A, {j} | K)
            for a, b in product(K, B):
                if table[12 + j][b] == 1:
                    put(a, b, 0)
        for b in (20, 21):
            possible = {a for a in A if table[a][b] != 0}
            assert len(possible) >= 3
            if len(possible) == 3:
                prescribe(b, A, possible)
    elif level is not None:
        u = level[1] if isinstance(level, tuple) and level[0] == "last" else None
        d = level[1] if isinstance(level, tuple) else None
        if u is not None:
            d = 0
        if d is not None:
            level = 2
        assert n == 2 and pair[1] == (2, 3)
        # Reconstruct the extra contacts on E directly from t1's B-list.
        neither = parts.pop(2)
        chosen = set(sorted(neither)[-level:])
        parts[2:2] = [neither - chosen, chosen]
        prescribe(13, A, {1} | chosen)
        for a, b in product(chosen, B):
            if table[13][b] == 1:
                put(a, b, 0)
        for b in (20, 21):
            possible = {a for a in A if table[a][b] != 0}
            assert len(possible) >= 3
            if len(possible) == 3:
                prescribe(b, A, possible)
        for a in A - X - neither:
            if any(table[a][b] == table[12][b] == 1 for b in B):
                put(a, 12, 0)

        if d is not None:
            assert pair == ((0, 2), (2, 3))
            private = parts.pop(4)
            assert len(private) == x
            hit = set(sorted(private)[:d])
            parts[4:4] = [cell for cell in (hit, private - hit) if cell]
            for a in private:
                possible = [b for b in B if table[a][b] != 0 and table[12][b] == 1]
                assert possible == [24]
                put(a, 12, a in hit)
                put(a, 24, a not in hit)

        if u is not None:
            assert x == 1 and d == 0
            rest = parts.pop(2)
            meet = set(sorted(rest)[:u])
            parts[2:2] = [meet, rest - meet]
            for a in rest:
                put(a, 12, a in meet)
            for a, b in product(meet, B):
                if table[12][b] == 1:
                    put(a, b, 0)
            witness = {a for a in A if table[a][12] != 0 and table[a][20] != 0}
            assert witness == meet
            if len(witness) == 1:
                put(next(iter(witness)), 20, 1)
            possible = {a for a in A if table[a][21] != 0}
            if len(possible) == 3:
                prescribe(21, A, possible)

    groups = parts + [{i} for i in range(10, 14)] + [set(range(14, 20))]
    groups += [{i} for i in range(20, 26)] + [set(range(26, 31))]
    assert sorted(i for g in groups for i in g) == list(range(31))

    def entry(g, h):
        values = {table[a][b] for a, b in product(g, h)}
        assert len(values) == 1
        return values.pop()

    contacts = [[entry(g, h) for h in groups] for g in groups]
    sizes = list(map(len, groups))

    def p(i):
        j = groups.index({i})
        return z.gram((j, j), (j, j))

    # Each root has exactly one private contact in each direction.
    # The eight remaining rows of this ten face another ten.
    rows = [
        linear([(37, z.one), (-200, p(0)), (-200, p(1))]),
        linear([(-3, z.one), (25, p(0)), (25, p(1))]),
    ]
    if tup is not None and x == y == 1:
        # The same two exchanges now hold for the shared neighbors.
        rows.append(linear([(37, z.one), (-200, p(10)), (-200, p(11))]))

    if both_case and h == 2:
        rows.append(linear([(37, z.one), (-200, p(12)), (-200, p(13))]))
    extra = set(normalize(rows))
    old = z.pos
    assert len(extra) == len(rows) and extra <= set(normalize(old))
    try:
        z.pos = [r for r in old if next(normalize([r])) not in extra]
        return conditions(z, sizes, contacts, order=(10, 10, 11), limit=8)
    finally:
        z.pos = old


def expected():
    patterns = reference_cases()
    assert sum(map(len, patterns.values())) == 96
    assert {p: set(proof.splits(p)) for p in proof.allpairs()} == patterns
    for pair, values in patterns.items():
        name = proof.keypair(pair)
        if name in proof.DIRECT:
            yield pair, None, None
            continue
        for tup in values:
            if name in proof.DEEP and tup in proof.POPS:
                n, x, y, e = tup
                assert n == 2 and pair[1] == (2, 3)
                # k neighbors in E, one root. B positions 0 and 1
                # each require at least three neighbors outside these k.
                ks = {k for k in range(e + 1) if k + 1 >= 3 and min(x, y) + e - k >= 3}
                assert ks == {2, 3}
                for level in ks:
                    if level == 2 and pair[0] == (2, 3) and x == 2:
                        # Both t rows have two neighbors in E, up to swapping roots.
                        assert y == 2 and e == 4
                        for h in range(3):
                            if e - (4 - h) + min(x, y) >= 3:
                                yield pair, tup, ("both", h)
                    elif level == 2 and pair[0] == (0, 2):
                        for d in range(x + 1):
                            if x == 1 and d == 0:
                                for u in range(1, e - level + 1):
                                    if y + e - level - u >= 3:
                                        yield pair, tup, ("last", u)
                            else:
                                yield pair, tup, ("private", d)
                    else:
                        yield pair, tup, level
            else:
                yield pair, tup, None


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = {proof.key(*case): case for case in expected()}
    assert len(cases) == 71
    assert set(cases.values()) == set(proof.cases())
    with gzip.open(proof.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, case in sorted(cases.items()):
        z = proof.build(*case)
        checked += inspect(z, *case)
        cert = data.pop(name)
        row = expand(z, cert)
        c, v = residual(z, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))]
        values.append(c + 10 * sum(map(abs, row[1:])))
        assert values[-1] < 0, name
        print(name, values[-1], flush=True)
    assert not data
    print(
        len(values),
        "certificates,",
        checked,
        "ordered column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
