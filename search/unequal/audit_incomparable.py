"""Audit the local refinements of the omission pattern (1,3,12)."""

from itertools import product

from audit_across import conditions, linear, normalize
from audit_seven_labels import audit_labels

Y, R = set(range(3)), set(range(3, 10))
A, X = set(range(10, 20)), 10
B, U = set(range(20, 31)), set(range(20, 25))
W, C = B - U, 24
OMIT = ({20}, {20, 21}, {22, 23})


def marked_contacts(table, R, J, E, miss, d2, put, prescribe, mark):
    # C and u_2 both see y1 and y3. Of these two positions only C sees y2.
    # In A, every neighbor of u_2 outside E belongs to D2.
    h, see_e0, k, see_j = mark
    assert len(E) == 4 and len(miss) == len(J) == len(d2) == 1
    (e0,) = miss
    (j,) = J
    assert table[e0][j] == 1
    assert 1 <= h <= 3 and see_e0 in (0, 1) and see_j in (0, 1, None)
    assert not (see_e0 and see_j)
    if see_e0:
        see_j = 0  # J-E0 is forced by maximality.
    seen = set(sorted(E - miss)[:h])
    A2 = d2 | seen | (miss if see_e0 else set())
    prescribe(21, d2 | E, A2)
    assert 3 <= len(A2) <= 5
    R0 = R - J
    K = set(sorted(R0)[:k]) if k is not None else set()
    if k is not None:
        assert 1 <= k + see_j <= 3
        prescribe(21, R0, K)
    if see_j is not None:
        put(j, 21, see_j)
    # Propagate through C and u_2 only. For a missing pair with
    # a member of R, all possible witnesses are in D2 or E. For
    # a missing pair with a member of E, no witness can be in Y.
    for y in (21, 24):
        for v, a in product(R, d2 | E):
            if table[y][v] == table[y][a] == 1:
                put(v, a, False)
        for side, other in [(R, d2 | E), (E, R)]:
            for v in side:
                if table[v][y] == 0:
                    witnesses = [
                        a for a in other if table[y][a] != 0 and table[a][v] != 0
                    ]
                    assert witnesses
                    if len(witnesses) == 1:
                        put(v, witnesses[0], True)
    return [J, K, R0 - K], [miss, seen, E - miss - seen]


def contacts(counts, r, j, mode="", mark=None):
    """Build the table from individual lists, then collapse to the marked groups."""
    assert set(counts) == {7, 4, 3, 2, 0} and sum(counts.values()) == 10
    s, m, l, t, e = (counts[i] for i in [7, 4, 3, 2, 0])
    assert 1 <= s <= 2 and 2 <= m <= 3 and 3 <= e <= 4
    assert 3 <= e - r <= e and 0 <= j <= 2 and (j or not r)
    J = set(range(3, 3 + j))
    common = set(range(10, 10 + s))
    d4 = set(range(10 + s, 10 + s + m))
    d3 = set(range(10 + s + m, 10 + s + m + l))
    E = set(range(20 - e, 20))
    d2 = A - common - d4 - d3 - E
    miss = set(sorted(E)[:r])
    hits = E - miss
    assert len(d2) == t
    lists = (common | d3, common | d3 | d2, common | d4)
    table = [[None] * 31 for _ in range(31)]

    def put(a, b, hit):
        assert table[a][b] in (None, int(hit))
        table[a][b] = table[b][a] = int(hit)

    def prescribe(x, side, neighbors):
        assert neighbors <= side
        for y in side:
            put(x, y, y in neighbors)

    for side in Y | R, A, B:
        for i in side:
            prescribe(i, side, set())
    prescribe(X, Y | R | B, Y | W)
    for i, lst in enumerate(lists):
        prescribe(i, A | B, lst | (U - OMIT[i]))
    # The lists at Y determine the possible U lists of each A vertex.
    for a in A:
        for pos in U:
            if any(a in lst and pos not in OMIT[i] for i, lst in enumerate(lists)):
                put(a, pos, False)
    for a in d3:
        # Must meet U minus {22,23} as it misses y_3.
        assert table[a][2] == 0
        put(a, 20, True)
    for a in d2:
        # Must meet U minus {20} as it misses y_1.
        assert table[a][0] == 0
        put(a, 21, True)
    prescribe(C, A | Y | R, hits | Y | J)
    for a, v in product(hits, J):
        put(a, v, False)
    if len(J) == 1:
        for a in miss:
            # The missing a,C pair must have a witness in J.
            put(a, next(iter(J)), True)
    # The two positions 22,23 both require a witness in d4 at y_3.
    d4groups, d2groups = [d4], [d2]
    first = {min(d4)}
    if mode in ("p0", "p1", "pa", "pb"):
        marked = d4 if mode == "pa" else first
        d4groups = [marked, d4 - marked]
        for a in marked:
            prescribe(a, U, {22} if mode == "p0" else {22, 23})
        if mode in ("p0", "pb"):
            for a in d4 - marked:
                prescribe(a, U, {23} if mode == "p0" else {22})
    elif mode.startswith("d"):
        k = int(mode[1:])
        assert 0 <= k <= len(d2)
        marked = set(sorted(d2)[:k])
        d2groups = [marked, d2 - marked]
        for a in d2:
            put(a, 20, a in marked)
    else:
        assert not mode
    rgroups, egroups = [J, R - J], [miss, hits]
    if mark is not None and j:
        rgroups, egroups = marked_contacts(
            table, R, J, E, miss, d2, put, prescribe, mark
        )
    elif mark is not None:
        # u_2 contacts D2 and a nonempty proper subset of E. With
        # J empty, a full E list forces N_T(u_2) inside Y, impossible.
        h, k = mark
        assert j == r == 0 and 3 <= h + len(d2) <= 5 and 0 < h < len(E)
        seen = set(sorted(E)[:h])
        egroups = [seen, E - seen]
        prescribe(21, A, d2 | seen)
        if k:
            K = set(sorted(R)[:k])
            rgroups = [K, R - K]
            assert 1 <= k <= 3
            prescribe(21, Y | R, {0, 2} | K)
            for v, a in product(K, seen | d2):
                put(v, a, False)
            # On K x (E-seen), every row needs a witness for
            # its missing C pair, and every column needs a witness
            # for its missing u_2 pair. A singleton forces all entries.
            if min(len(K), len(E - seen)) == 1:
                for v, a in product(K, E - seen):
                    put(v, a, True)
    parts = [
        {0},
        {1},
        {2},
        *rgroups,
        {X},
        common - {X},
        *d4groups,
        d3,
        *d2groups,
        *egroups,
    ]
    parts += [{i} for i in sorted(U)] + [W]
    parts = [g for g in parts if g]
    assert sorted(i for g in parts for i in g) == list(range(31))

    def contact(g, h):
        entries = {table[i][k] for i, k in product(g, h)}
        assert len(entries) == 1
        return entries.pop()

    grouped = [[contact(g, h) for h in parts] for g in parts]
    return parts, grouped


def limits(parts, table):
    """Independently bound the seven-event list of each member of each target group."""
    starts = [i for i, g in enumerate(parts) if g <= R]
    bounds = {}
    for i, g in enumerate(parts):
        if g <= Y | R or X in g:
            continue
        fixed = {v for v in Y if table[i][v] == 1}
        if C in g:
            j = sum(len(parts[k]) for k in starts if table[i][k])
            if j:
                bounds[i] = (j, j)
            continue
        possible = set()
        for d in range(3, 6 if g <= B else 7):
            t = d - len(fixed)
            if t < 1:
                # All Y hits would duplicate x in A (all B groups other
                # than C see strictly fewer than three members of Y).
                assert g <= A and fixed == Y
                continue
            if g <= A:
                u = sum(table[i][h] != 0 for h, k in enumerate(parts) if k <= U)
                # Need at least 3-u W neighbors. Their distinct T lists
                # must have size at least three inside 7-t places.
                if u <= 2 and 7 - t < 3 or u <= 1 and 7 - t < 4:
                    continue
            possible.add(t)
        bounds[i] = (min(possible), max(possible))
    return tuple(starts), bounds


def inspect(z, counts, r, j, mode="", lifted=None, mark=None):
    """Check all base and scalar constraints, then any additional simplex blocks."""
    parts, table = contacts(counts, r, j, mode, mark)
    sizes = list(map(len, parts))
    _T, A0, B0 = z.C
    assert [set().union(*(parts[i] for i in c)) for c in z.C] == [Y | R, A, B]
    # The first two Y lists differ by one on the B side and by t on
    # the A side. The other pairs do not admit an exchange on both sides.
    L = [{k for k in A0 if table[i][k]} for i in range(3)]
    H = [{k for k in B0 if table[i][k]} for i in range(3)]
    assert L[0] < L[1] and H[1] < H[0] and len(H[0] - H[1]) == 1
    assert all(len(H[i] - H[2]) >= 2 for i in range(2))
    t = sum(sizes[k] for k in L[1] - L[0])
    assert t == counts[2] and t > 0
    rows = []

    def pair(i, k, num, den):
        assert sizes[i] == sizes[k] == 1
        # The groups of Y and the comparable pair in A are fixed.
        assert all(g[i] == i and g[k] == k for g in z.autos)
        rows.append(
            linear(
                [(num, {0: 1}), (-den, {z.ids["p", i]: 1}), (-den, {z.ids["p", k]: 1})]
            )
        )

    pair(0, 1, *((73, 500) if t == 1 else (4, 25)))
    shared = L[0] & L[1] & L[2]
    assert len(shared) == counts[7]
    if len(shared) == 2:
        pair(*sorted(shared), 8, 45)
    extra = set(normalize(rows))
    old = z.pos
    assert extra <= set(normalize(old))
    try:
        z.pos = [row for row in old if next(normalize([row])) not in extra]
        checked = conditions(z, sizes, table, order=(10, 10, 11))
    finally:
        z.pos = old
    added = 0
    if lifted is not None:
        assert lifted.C == z.C and table == [
            [lifted.adj(i, k) for k in z.V] for i in z.V
        ]
        added = audit_labels(z, lifted, sizes, table, *limits(parts, table))
    return checked, added


def populations():
    # A profiles correspond to seeing all Y, y3, y12, y2 or none.
    # No other possibility satisfies the reversal for the (1,3,12) lists.
    allowed = []
    for s, m, l, t in product(range(1, 3), range(1, 5), range(1, 4), range(1, 3)):
        e = 10 - s - m - l - t
        totals = (s + l + 4, s + l + t + 3, s + m + 3)
        if (
            e >= 3
            and min(totals[1:]) >= 6
            and totals[0] >= 7
            and max(totals) <= 8
            and sum(totals) <= 23
        ):
            allowed.append({7: s, 4: m, 3: l, 2: t, 0: e})
    assert len(allowed) == 11
    return allowed


def positions(co):
    # All three Y and no A neighbor meeting Y can see the common position.
    # A miss in E always needs a witness outside Y.
    e = co[0]
    return {
        (e - a, t - 3)
        for a, t in product(range(3, 6), repeat=2)
        if a <= e and (a == e or t > 3)
    }


def witnesses(co):
    # M3 = {22,23}. Every D4 row sees a nonempty subset. Both
    # positions must be covered by maximality on the missing pairs at y3.
    m = co[4]
    modes = set()
    for assignment in product((4, 8, 12), repeat=m):
        if set(assignment) in ({4}, {8}):
            continue
        if 12 in assignment:
            modes.add("p1")
        else:
            assert min(assignment.count(4), assignment.count(8)) == 1
            modes.add("p0")
    assert modes == {"p0", "p1"} if 2 <= m <= 3 else modes == {"p1"}
    return modes


def mark_k(co):
    # J empty. u2 sees D2 and part of E on one side,
    # y1,y3 and K on the other. K always needs a witness
    # in E outside N_A(u2) by maximality at the common position.
    t, e = co[2], co[0]
    return {(a - t, b - 2) for a, b in product(range(3, 6), repeat=2) if 0 <= a - t < e}


def mark_j(co):
    # If C misses one of four E and sees a single J, the missing
    # event E0 sees J. Track whether each is adjacent to u2, and
    # the number of further neighbors of u2 in the remaining E,R.
    assert co[0] == 4 and co[2] == 1
    roles = set()
    for left, right in product(range(3, 6), repeat=2):
        for see_e0, see_j in ((0, 0), (0, 1), (1, 0)):
            h, k = left - 1 - see_e0, right - 2 - see_j
            if h > 3 or k < 0:
                continue
            # A missing u2, C-hit pair has a witness in R outside
            # J. Conversely every such R-neighbor needs a witness
            # for C in the three E hits outside the u2 list.
            if (h == 3) != (k == 0):
                continue
            roles.add((h, see_e0, k, see_j))
    return roles


def expected():
    from six_roles import populations as indexing

    seq = (1, 3, 12)
    cases = {}
    pending = populations()
    for i, (co, _) in enumerate(indexing(seq)):
        if co not in pending:
            continue
        pending.remove(co)
        s, m, l, t, e = [co[a] for a in (7, 4, 3, 2, 0)]
        if m == 1 or l == 3:
            cases[f"family34_{i:02}"] = (co, None, None, "base", None)
            continue
        for r, j in sorted(positions(co)):
            tag = f"ystar4_{i:02}_{r}{j}"
            if s == 2 and ((t == 2 and j < 2) or (r == j == 1)):
                for mode in witnesses(co):
                    cases[mode + tag] = (co, r, j, mode, None)
            elif s == 1 and e == 3 and j == 0:
                for h, k in mark_k(co):
                    cases[f"yk{i}_{h}{k}"] = (co, r, j, "", (h, k))
            elif s == 1 and r == j == 1:
                # The h=2,a=0 system leaves the J and K contacts open.
                # All other systems use the exact list sizes.
                for h, a, k, b in mark_j(co):
                    if h == 2 and a == 0:
                        k = b = None
                    name = f"y13_{h}{a}" + (f"_{k}{b}" if k else "")
                    cases[name] = (co, r, j, "", (h, a, k, b))
            else:
                lifted = s == 1 and ((t == 2 and j == 1) or (r == 1 and j == 2))
                cases[("lift" if lifted else "") + tag] = (
                    co,
                    r,
                    j,
                    "lift" if lifted else "",
                    None,
                )
    assert not pending and len(cases) == 46
    return cases


def audit(models, certificates):
    """Check all contacts and inequalities, then compare the two integer expansions."""
    from copy import copy

    from verify import residual

    from audit_five import expand
    from audit_six_roles import contacts as original

    if not __debug__:
        raise RuntimeError("Enable assertions")
    pending = expected()
    data = dict(certificates)
    values = []
    base = added = 0
    for name, z in models:
        co, r, j, mode, mark = pending.pop(name)
        if mode == "base":
            base += conditions(z, *original((1, 3, 12), co), order=(10, 10, 11))
        else:
            old = z
            lifted = None
            if mode == "lift":
                # Separate the equations in the original coordinates and
                # the ordinary Gram blocks. Check this part independently
                # before reconstructing all seven-event constraints.
                assert len(z.autos) == 2
                old = copy(z)
                old.ids = {k: v for k, v in z.ids.items() if k[0] != "label"}
                assert set(old.ids.values()) == set(range(len(old.ids)))
                old.eq = [row for row in z.eq if max(row, default=0) < len(old.ids)]
                old.blocks = z.blocks[: 2 + sum(n > 1 for n in z.n)]
                lifted = z
                mode = ""
            n, t = inspect(old, co, r, j, mode, lifted, mark)
            base += n
            added += t
        cert = data.pop(name)
        row = expand(z, cert)
        c, v = residual(z, cert)
        assert row == [c] + [v.get(i, 0) for i in range(1, len(row))]
        values.append(c + 10 * sum(map(abs, row[1:])))
        assert values[-1] < 0, name
    assert not pending and not data
    print(
        len(values),
        "certificates,",
        base,
        "ordered column pairs,",
        added,
        "added entries, largest upper bound",
        max(values),
    )


def main():
    import gzip
    import json

    import six_incomparable as proof
    from audit_five import unique
    from six_roles import key

    with gzip.open(proof.FILE, "rt") as fp:
        data = json.load(fp, object_pairs_hook=unique)
    old = {key(s, c) for s, c, op in proof.before()}
    new = {key(s, c) for s, c, op in proof.remaining()}
    assert len(old) == 134 and len(new) == 123
    assert old - new == {key(proof.PATTERN, c) for c in populations()}
    for seq, _, _ in proof.remaining():
        assert all(m & ~n for m in seq for n in seq if m != n)

    def models():
        for case in proof.cases():
            print(case[0], flush=True)
            yield case[0], proof.build(*case)

    audit(models(), data)


if __name__ == "__main__":
    main()
