"""Recheck the 58 local tests of FIVE_COMBINED.md with a second Gram construction."""

import gzip
import json
from itertools import product

import five_combined as proof
from audit_five import expand, unique


def choices(k):
    """One endpoint or neither on each of k disjoint pairs."""
    for row in product((0, 1, 2), repeat=k):
        yield sum(x << (2 * i) for i, x in enumerate(row))


def signature(shape, x, y=None):
    if shape == "path":

        def reflect(z):
            return 4 * (z & 1) + (z & 2) + (z >> 2)

        assert not (x & 2 and x & 5)
        if x in (0, 5):
            return x, min(y, reflect(y))
        return (min(x, reflect(x)),)
    if shape == "four" and x.bit_count() != 3:
        return (x.bit_count(),)
    assert y is not None
    joint = sum(bool(x & (3 << (2 * i))) and bool(y & (3 << (2 * i))) for i in range(4))
    a, b = x.bit_count(), y.bit_count()
    if shape == "three":
        a, b = sorted((a, b))
    # Counts of first hits, second hits, shared pairs and shared endpoints.
    return a, b, joint, (x & y).bit_count()


def cover():
    want = {}
    path = [z for z in range(8) if not (z & 2 and z & 5)]
    for x, y in product(path, repeat=2):
        want["path", signature("path", x, y)] = 5605
    for x, y in product(choices(4), repeat=2):
        want["four", signature("four", x, y)] = 7302
    for x, y in product(choices(3), repeat=2):
        key = signature("three", x, y)
        if key in [(1, 2, 0, 0), (2, 2, 1, 0)]:
            bound = 9003
        elif x == y and x.bit_count() == 2:
            bound = 8920
        else:
            bound = 8989
        want["three", key] = bound
    for shape, masks, bound in proof.tests():
        assert want.pop((shape, signature(shape, *masks))) == bound
    assert not want


def check_entries(s, shape, masks, score):
    support = {"path": [3, 6], "three": [3, 12, 48], "four": [3, 12, 48, 192]}[shape]
    hits = support + list(masks)
    k, m, n = len(support), len(hits), max(support).bit_length()

    def f(*key):
        return proof.Form({s.ids[(key,)]: 1})

    def mass(i):
        return f("mass", i)

    def edge(i, j):
        return f("edge", i, j) if hits[i] & (1 << (j - m)) else proof.Form()

    labels = [(i, u) for i in range(m + n) for u in "fPT"]

    def gram(i, u, j, v):
        l, r = sorted((i, j))
        across = l < m <= r
        if u == v == "f":
            if across:
                return edge(l, r)
            return mass(i) if i == j else proof.Form()
        if "P" in (u, v):
            if "T" in (u, v):
                if i == j:
                    return proof.Form()
                return f("mixed", i, j) if u == "P" else f("mixed", j, i)
            return proof.Form() if across and edge(l, r) else f("P", l, r)
        if "f" in (u, v) and across:
            return edge(l, r)
        if l < k and r < m and not hits[l] & hits[r]:
            return proof.Form()
        return f("T", l, r)

    state = [s.one] + [mass(i) for i, _ in labels]
    rows = [state] + [[mass(i)] + [gram(i, u, j, v) for j, v in labels] for i, u in labels]
    assert s.blocks == [rows]
    assert s.eq == [mass(i) - proof.total(edge(i, j) for j in range(m, m + n)) for i in range(k)]
    residual = (1 - m) * s.one + (m + 7) * proof.total(mass(i) for i in range(m))
    residual -= 8 * proof.total(f("mixed", i, j) for i, j in product(range(m), repeat=2) if i != j)
    rows = [residual] + [s.one - 9 * mass(i) for i in range(m + n)]
    rows.extend(19881 * s.one - 210825 * mass(i) for i in range(k))
    x = proof.total(mass(i) for i in range(k))
    if shape == "path":
        rows.append(16137 * s.one - 90000 * x)
    if shape == "three":
        lhs = 18 * (x + mass(k) + mass(k + 1))
    elif len(masks) == 1:
        lhs = 9 * x + 36 * mass(k)
    else:
        rows.append(9 * (mass(k) - mass(k + 1)))
        lhs = 9 * x + 9 * mass(k) + 27 * mass(k + 1)
    rows.append(1000 * lhs - score * s.one)
    assert rows == s.pos
    return len(state) ** 2


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cover()
    data = json.loads(gzip.decompress(proof.FILE.read_bytes()), object_pairs_hook=unique)
    entries, upper = 0, []
    for test in proof.tests():
        s = proof.model(*test)
        entries += check_entries(s, *test)
        values = expand(s, data.pop(str(test)))
        upper.append(values[0] + sum(map(abs, values[1:])))
    assert not data and max(upper) < 0
    print(len(upper), "tests,", entries, "entries, largest upper bound", max(upper))


if __name__ == "__main__":
    main()
