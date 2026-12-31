"""Reconstruct the list tables and projection conditions of SIX_FOUR_POSITIONS.md."""

import argparse
import gzip
import json
from collections import Counter
from itertools import combinations, permutations, product

from audit_balanced import f, form, gram, ldl, sub
from six_four_positions import EXCLUDED, FILE, REMAINING, SHORT, matrices


def orbit(ell, lists):
    """Relabel E while preserving the unindexed lists up to exchange."""
    images = set()
    for p in permutations(range(6 - ell)):
        if ell == 2 and set(p[:2]) != {0, 1}:
            continue
        moved = tuple("".join(sorted(str(p[int(i)]) for i in s)) for s in lists)
        images.update(permutations(moved))
    return images


def coverage(ell):
    # All choices of the indexed lists before any test, with labels fixed.
    alphabet = "0123" if ell == 2 else "012"
    possible = [
        "".join(c)
        for k in range(2, len(alphabet) + 1)
        for c in combinations(alphabet, k)
    ]
    full = set(product(possible, repeat=ell))
    initial = set()
    for lists in SHORT[ell]:
        assert len(lists) == ell - 1
        for small in orbit(ell, lists):
            for last in possible:
                initial.update(permutations(small + (last,)))
    if ell == 2:
        direct = {t for t in full if any("0" in s and "1" in s for s in t)}
    else:
        direct = {t for t in full if t.count("012") >= 2}
    assert initial == direct
    taken = initial.copy()
    totals = [len(taken)]
    for table in (EXCLUDED, REMAINING):
        before = len(taken)
        for lists in table[ell]:
            part = orbit(ell, lists)
            assert not part.intersection(taken)
            taken.update(part)
        totals.append(len(taken) - before)
    assert taken == full
    assert totals == ([72, 24, 25] if ell == 2 else [10, 48, 6])
    return totals


def conditions(ell, lists):
    # Construct A masks directly from the four S events, the d_i and
    # the membership of each E event in the unindexed and indexed lists.
    bits = [1 << (4 - ell + i) for i in range(len(lists))]
    masks = [0] * (4 + ell - len(lists)) + bits
    base = (3, 3, 1, 2) if ell == 2 else (1, 1, 1)
    for i, mask in enumerate(base):
        masks.append(mask + sum(b for b, s in zip(bits, lists) if str(i) in s))
    assert len(masks) == 10
    groups = sorted(Counter(masks).items())
    marks = 4 - ell + len(lists)

    def triple(j):
        return tuple(f(3 * j + k) for k in (1, 2, 3))

    psi = f(0)
    X = [triple(j) for j in range(marks)]
    Y = [triple(marks + j) for j in range(len(groups))]
    eq, pos = [], []

    def zero(u, v):
        eq.append(form((1, u, v)))

    def same(u, v, r, s):
        eq.append(form((1, u, v), (-1, r, s)))

    def bounds(m, u, p, q):
        pos.append(form((m, psi, psi), (-9, u, psi)))
        if m == 1:
            zero(p, q)
        else:
            pos.append(form((m - 1, u, psi), (-8, p, q)))

    for index in range(3):
        diff = sub(*(x[index] for x in Y))
        zero(diff, diff)
    for side, sizes in [(X, [1] * marks), (Y, [m for _, m in groups])]:
        for m, (u, p, q) in zip(sizes, side):
            pos.append(form((1, u, psi)))
            bounds(m, u, p, q)
            same(u, u, u, psi)
            same(p, psi, u, psi)
            same(q, psi, u, psi)
            for _, r, s in side:
                same(p, r, u, r)
                same(q, s, u, s)
        for a, b in combinations(side, 2):
            zero(a[0], b[0])
    bounds(10 - marks, *(sub(*column) for column in zip(*X)))
    for (mask, m), (y, r, s) in zip(groups, Y):
        # The deficit m - 9 p is at least 17/20 if the group contains S
        # and at most 3/20 otherwise.
        sign = 1 if not mask else -1
        pos.append(
            form(
                (20 * sign * m, psi, psi),
                (-180 * sign, y, psi),
                (-17 if not mask else 3, psi, psi),
            )
        )
        for i, (x, p, q) in enumerate(X):
            same(x, y, p, y)
            same(x, y, x, r)
            same(q, s, x, s)
            same(q, s, q, y)
            zero(q if mask & (1 << i) else x, y)
    return eq, pos


def run(ell=2):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data = json.loads(gzip.decompress(FILE.read_bytes()))
    expected = set()
    count = 0
    print("ell", ell, "short test, full test, remaining", coverage(ell))
    for lists in SHORT[ell] + EXCLUDED[ell]:
        name = "-".join((str(ell), *lists))
        expected.add(name)
        cert = data[name]
        size, eq, pos = matrices(ell, lists)
        eq, pos = gram(size, eq), gram(size, pos)
        a, b = conditions(ell, lists)
        assert Counter(a) == Counter(eq)
        assert Counter(b) == Counter(pos)
        count += len(a) + len(b)
        assert all(type(u) is int for u in cert)
        assert all(u <= 0 for u in cert[len(a):])
        G = [[0] * size for _ in range(size)]
        for coeff, terms in zip(cert, eq + pos, strict=True):
            for i, j, v in terms:
                G[i][j] += coeff * v
                G[j][i] += coeff * v
        ldl(G)
    assert expected == {name for name in data if name.startswith(f"{ell}-")}
    assert (len(expected), count) == {2: (9, 2892), 3: (5, 1552)}[ell]
    print(len(expected), "certificates,", count, "scalar conditions reconstructed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ell", type=int, choices=(2, 3), default=2)
    run(parser.parse_args().ell)
