"""Reconstruct the last four cases at a six from the eleven."""

from itertools import permutations, product

import six_matching
import six_origin as proof
from audit_empty import E, R, W, ag, audit, bg, check, groups
from audit_seven_labels import audit_labels


def coverage():
    positions = range(3)
    # Choose the matching as the diagonal. Each column has zero or one extra member.
    cycle = [{0, 1}, {0, 2}, {1, 2}]
    paired = cycles = 0
    for extra in product(positions, repeat=3):
        lists = [{i, b} for i, b in enumerate(extra)]
        if any(
            i not in lists[j] and j not in lists[i]
            for i, j in permutations(positions, 2)
        ):
            paired += 1
        else:
            assert all(a in lists for a in cycle)
            cycles += 1
    assert (paired, cycles) == (25, 2)
    print(
        paired,
        "patterns with two opposite absences,",
        cycles,
        "orientations of the cycle",
    )


def cases():
    expected = {("hall", 1, 2), ("hall", 2, 3), ("pair", 1, 3), ("356", 1, 3)}
    assert set(proof.cases()) == expected and len(list(proof.cases())) == len(expected)
    total = 0
    for mode, k, h in proof.cases():
        J = {3 + k}
        K = set(range(3, 3 + k))
        H = set(range(25, 25 + h))
        new = (
            groups + [K, J, R - K - J] + ag + [[e] for e in sorted(E)] + bg + [H, W - H]
        )
        forced = {i + 21: (E, {i + 18}) for i in range(3)}
        if mode == "356":
            forced = {
                b: (E - {e}, E - {e})
                for b, e in zip((21, 22, 23), (20, 19, 18), strict=True)
            }
        elif mode == "pair":
            forced[22] = (E - {20}, {19})
            forced[23] = (E - {19}, {20})
        z = proof.build(mode, k, h)
        old = z if mode == "356" else six_matching.build(mode, k, h, 1)
        checked = check(old, new, J, marked=(K, H, forced))
        if mode != "356":
            # 6=x, 7=c, 8..10=D, 11..13=E, 14..16=b_i, 17=star.
            limits = {7: (k, k), 17: (1, 1)}
            for d in (8, 9, 10):
                limits[d] = (2, 3)
            for e in (11, 12, 13):
                limits[e] = (3, 5)
            for b in (14, 15, 16):
                limits[b] = (1, 3)
            for w in (18, 19):
                limits[w] = (3, 5)
            table = [[old.adj(i, j) for j in old.V] for i in old.V]
            assert z.C == old.C and table == [[z.adj(i, j) for j in z.V] for i in z.V]
            total += audit_labels(old, z, list(map(len, new)), table, (3, 4, 5), limits)
        yield proof.key(mode, k, h), z, checked
    print(total, "entries in projected simplex blocks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coverage()
    audit(proof.FILE, cases())
