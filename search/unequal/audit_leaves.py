"""Reconstruct local parameter ranges and compare the two integer expansions."""

import gzip
import json
from itertools import product

import leaf_width
import outgoing_leaves as leaves
from audit_five import expand, unique
from verify import residual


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
        missed = (3, 4, 7)[n-1]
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
                for k in overlaps(n, u-1):
                    yield "chain", (n, r, j, u, k, 0)
            for j in onward(n, 10):
                for k, l in product(overlaps(n, u), overlaps(j, r)):
                    if (u, n, k) <= (j, r, l):
                        yield "distinct", (n, r, j, u, k, l)


def paired():
    data = read(leaves.FILE)
    params = set(parameters())
    assert params == {(mode, p) for mode in leaves.MODES for p in leaves.profiles(mode)}
    for mode, tests in data.items():
        covered = set()
        gaps = []
        for record in tests:
            bounds = record["bounds"]
            selection = [p for tag, p in params if tag == mode and all(
                a <= v <= b for v, (a, b) in zip(p, bounds, strict=True)
            )]
            assert selection and not covered.intersection(selection)
            covered.update(selection)
            for p in selection:
                counts = leaves.sizes(mode, *p)
                assert [sum(t for _, t in part) for part in counts] == [10, 10, 11]
                assert min(t for part in counts for _, t in part) >= 0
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
