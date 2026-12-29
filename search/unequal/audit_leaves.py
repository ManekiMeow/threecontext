"""Reconstruct local parameter ranges and compare the two integer expansions."""

import gzip
import json
from itertools import combinations, product

import leaf_width  # isort: skip
# leaf_width loads the shared certificate modules from the adjacent directory.
from verify import residual

import outgoing_leaves as leaves
from audit_five import expand, unique


def read(path):
    with gzip.open(path, "rt") as file:
        return json.load(file, object_pairs_hook=unique)


def check(s, cert, cap):
    v = expand(s, cert)
    c, r = residual(s, cert)
    assert v == [c] + [r.get(i, 0) for i in range(1, len(v))]
    upper = v[0] + cap * sum(map(abs, v[1:]))
    assert upper < 0
    return upper


def widths():
    tests = set()
    for b in (10, 11):
        a = 21 - b
        # The n+1 reverse neighbors need h >= n+2 available.
        # The target meets at least three other events, so h <= a-3.
        for n in (3, 4):
            for h in range(n + 2, a - 2):
                if (n == 4 and b == 11) or (n == 3 and h < 7):
                    tests.add((b, n, h))
    assert tests == set(leaf_width.TESTS)
    certs = read(leaf_width.DATA)
    worst = max(check(leaf_width.Width(*key), certs.pop(str(key)), 530) for key in tests)
    assert not certs
    print(len(tests), "width tests, largest upper bound", worst)


def overlaps(p, q):
    """Intersection range of two fixed-size subsets of a nine."""
    return range(max(0, p + q - 9), min(p, q) + 1)


def parameters():
    # Allow all onward contacts consistent with expansion and the width test.
    def onward(n, size):
        missed = (3, 4, 7)[n - 1]
        return range(3, size - missed + 1)

    for n, r in product(range(1, 4), repeat=2):
        yield "shared", (n, r, 3, 3, 0, 0)
        for k in overlaps(n, r):
            yield "same", (n, r, 0, 0, k, 0)
        for u in onward(r, 10):
            for j in onward(n, 11):
                # If b and c meet, their A-lists are disjoint.
                if n + u <= 9:
                    yield "meet", (n, r, j, u, 0, 0)
                for k in overlaps(n, u - 1):
                    yield "chain", (n, r, j, u, k, 0)
            for j in onward(n, 10):
                for k, l in product(overlaps(n, u), overlaps(j, r)):
                    if (u, n, k) <= (j, r, l):
                        yield "distinct", (n, r, j, u, k, l)


def contacts(mode, s):
    # Determine all edge statuses from the singleton lists, marker masks and
    # allowed completions directly, then close triangles on the forced edges.
    # Use one representative from every nonempty group.
    nodes = [(a, t) for a, gs in enumerate(s) for t, m in gs.items() if m]
    sides = [[v for v in nodes if v[0] == a] for a in range(3)]
    known = {}
    markers = {t: (a, t) for a, t in nodes if isinstance(t, str)}

    def setedge(i, j, e):
        if isinstance(i, str):
            i = markers[i]
        if isinstance(j, str):
            j = markers[j]
        assert i[0] != j[0]
        if (i, j) in known:
            assert known[i, j] == e
        known[i, j] = known[j, i] = e

    def lock(i, t):
        for v in sides[markers[t][0]]:
            setedge(i, v, v == markers[t])

    def complete(i, t, exclude=()):
        side = 3 - markers[i][0] - markers[t][0]
        for v in sides[side]:
            if v[1] not in exclude:
                setedge(i, v, not known[markers[t], v])

    lock("x", "b")
    if mode == "same":
        lock("x", "c")
        setedge("b", "c", False)
    else:
        lock("y", "b" if mode == "shared" else "c")
        if mode in ("chain", "meet"):
            setedge("b", "c", mode == "meet")
    for v in nodes:
        if isinstance(v[1], str) or mode == "same" and v[0] != 0:
            continue
        for t, bit in [("b", 1), ("c", 2)]:
            if t in markers and markers[t][0] != v[0]:
                setedge(v, t, bool(v[1] & bit))
    if mode != "same":
        complete("x", "b")
        complete("y", "b" if mode == "shared" else "c", ["x"] if mode in ("chain", "meet") else [])
    for i, j in combinations(nodes, 2):
        if i[0] != j[0] and any(known.get((i, k)) and known.get((j, k)) for k in nodes):
            setedge(i, j, False)
    for i, j in combinations(nodes, 2):
        r = leaves.relation(mode, i[0], j[0], i[1], j[1])
        assert r is None or r == (0 if i[0] == j[0] else known.get((i, j))), (mode, s, i, j, r)


def paired():
    data = read(leaves.FILE)
    params = set(parameters())
    assert params == {(mode, p) for mode in leaves.MODES for p in leaves.profiles(mode)}
    for mode, tests in data.items():
        covered = set()
        gaps = []
        for record in tests:
            bounds = record["bounds"]
            selection = [
                p
                for tag, p in params
                if tag == mode and all(a <= v <= b for v, (a, b) in zip(p, bounds, strict=True))
            ]
            assert selection and not covered.intersection(selection)
            covered.update(selection)
            for p in selection:
                counts = leaves.sizes(mode, *p)
                assert [sum(t for _, t in part) for part in counts] == [10, 10, 11]
                assert min(t for part in counts for _, t in part) >= 0
                contacts(mode, [dict(part) for part in counts])
            s = leaves.system(mode, selection)
            assert max(s.n) <= 10
            gaps.append(check(s, record["cert"], 10))
        print(mode, len(covered), "profiles,", len(tests), "tests, largest upper bound", max(gaps))
        params -= {(mode, p) for p in covered}
    assert not params


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    widths()
    paired()
