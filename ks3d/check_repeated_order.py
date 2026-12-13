"""Fixed identities and cyclic tables in sections 48–76.

All rows checked here are given explicitly in the proofs. The arguments
that these rows suffice are in the notes.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp


def interval(i, length):
    return {(i+j) % 15 for j in range(length)}


def regroup(starts, step, indices, partners):
    """Check the five F factors using the multiset of height indices."""
    assert {i % 5 for i in starts} == set(range(5))
    assert sorted(partners) == sorted(starts)
    endpoints = lambda seq, d: Counter((i+j) % 15 for i in seq for j in (0, d))
    assert endpoints(starts, step) == endpoints(indices, 5)
    assert len(endpoints(starts, step)) == 10
    for j, i in zip(indices, partners):
        if step == 1:
            assert i in interval(j, 5)
        else:
            remaining = set(range(15)) - interval(j, 5) - interval(i, 2)
            assert len(remaining) == 8
            assert any(interval(k, 3) <= remaining for k in remaining)


def check_products():
    # Section 51, long pairs.
    thirds = [0, 3, 6, 9, 12]
    regroup(thirds, 2, thirds, [12, 0, 3, 6, 9])
    regroup([0, 12, 9, 1, 8], 2, [9, 10, 3, 11, 12], [0, 1, 12, 8, 9])
    regroup([0, 12, 4, 1, 8], 2, [10, 1, 12, 3, 14], [0, 12, 4, 1, 8])
    # Section 57, short pairs.
    regroup(thirds, 1, [1, 4, 7, 10, 13], [3, 6, 9, 12, 0])
    regroup([0, 6, 12, 8, 4], 1, [0, 1, 7, 8, 4], [0, 4, 8, 12, 6])
    regroup([0, 6, 2, 8, 4], 1, [0, 1, 2, 3, 4], [0, 2, 4, 6, 8])
    F, X = sp.symbols("F:15", positive=True), sp.symbols("X:15", positive=True)
    h2 = [F[j-5]*F[j]/F[(j+5) % 15] for j in range(15)]
    ratio = sp.prod(h2[j]*h2[j+1]/X[j]**2 for j in (11, 0, 4))
    numerator = F[11]**2*F[0]**2*F[12]*F[14]*F[7]*F[4]
    denominator = F[9]*F[2]*(X[11]*X[0]*X[4])**2
    assert sp.cancel(ratio - numerator/denominator) == 0
    # Sections 61 and 64.
    assert h2[0]*h2[1]*h2[4]*h2[5] == F[0]**2*F[1]*F[14]*F[4]*F[11]/(F[6]*F[9])
    assert h2[0]*h2[9] == F[0]*F[4]*F[10]*F[9]/(F[14]*F[5])
    # Section 70. The unused internal gaps vanish at three consecutive triples.
    zero = {0, 1, 3, 4, 6, 7}
    assert interval(1, 5)-zero == interval(2, 5)-zero
    for i, j in ((0, 13), (3, 5), (12, 11), (6, 7)):
        assert interval(i, 5)-zero <= interval(j, 5)-zero
    prod = h2[0]*h2[2]*h2[6]*h2[8]
    expected = F[1]**2*F[10]*F[8]*F[0]*F[3]*F[12]*F[6]/(F[13]*F[5]*F[11]*F[7])
    assert sp.cancel(prod.subs(F[2], F[1])-expected) == 0


def layout_squares(starts):
    """Use a single symbol for the sine of each consecutive sum of gaps."""
    labels = dict(zip(starts, "ABCDEFG", strict=True))
    F = [sp.Symbol("".join(labels.get((j+k) % 15, "") for k in range(5)))
         for j in range(15)]
    return [F[j-5]*F[j]/F[(j+5) % 15] for j in range(15)]


def check_four_triples():
    B, C, D, E, F = sp.symbols("B C D E F")
    BC, CD, DE, EF, FG = sp.symbols("BC CD DE EF FG")
    ABC, BCD, CDE, DEF, FGA, GAB, GABC = sp.symbols("ABC BCD CDE DEF FGA GAB GABC")
    # Sections 62 and 63.
    h = layout_squares([0, 1, 4, 7, 8, 11, 14])
    k = {i: h[i-2]*h[i] for i in (4, 7, 11, 14)}
    assert k[4] == C*GAB**2*CDE/(DEF*F)
    assert k[7] == DE*ABC*DEF*C/(FG*GAB)
    assert k[11] == F*CDE*FGA*DE/(GAB*BC)
    assert k[14] == GAB**2*DEF*F/(C*CDE)
    assert k[7]*k[14] == DE*ABC*DEF**2*GAB*F/(FG*CDE)
    assert h[7]*h[8] == DEF*C*EF*CD/GAB**2
    assert h[0]*h[1] == ABC*FG*BC*FGA/DE**2
    assert h[3]/h[2] == CD*DEF/(EF*C)
    assert h[2]*h[14] == GAB**2*C*F/(DEF*CDE)
    # Eliminate tan C = sin s cos s using u = sin s and v = cos s.
    u, v = sp.symbols("u v")
    assert sp.rem(v**2*(v-u*u*v)-u*v-v*(v**4-u), u**2+v**2-1, u) == 0
    assert sp.sqrt(3)/4 > sp.sqrt(2)-1
    assert sp.sin(sp.pi/8)**2 > sp.sin(sp.pi/24)
    # Sections 64 and 65.
    h = layout_squares([0, 1, 2, 5, 8, 11, 14])
    assert h[4]*h[9] == DE**2 and h[8]*h[13] == EF**2
    assert h[6]*h[11] == E**2
    assert h[6]*h[8] == E*BCD*EF*D/(FGA*GABC)
    assert h[1]*h[2] == BCD*FGA*CD*GAB/(E*EF)
    assert h[6]*h[8]*h[1]*h[2]/B**2 == BCD**2*CD*GAB*D/(B**2*GABC)


def check_lists():
    # Sections 62 and 64. Convert angular offsets to slots directly.
    def targets(slot, direction):
        return tuple((slot+4*direction*j) % 15 for j in (-2, 1, 6))

    assert targets(4, 1) == (11, 8, 13)
    assert targets(5, -1) == (13, 1, 11)
    assert targets(5, 1) == (12, 9, 14)
    assert targets(6, -1) == (14, 2, 12)
    assert targets(11, 1) == (3, 0, 5)
    assert targets(12, -1) == (5, 8, 3)
    # Sections 66 and 67. A full lower ray can add only the middle residue.
    for j in (0, 7, 11, 1, 5, 9):
        assert targets(j, -1)[2] % 5 == targets(j+2, 1)[2] % 5 == (j+1) % 5


def check_nine():
    # Section 52. Indices in the first column are in steps of four.
    rows = [
        ([0, 2, 9, 1, 8], [3, 5, 7, 9, 11, 13], set(), set(), set()),
        ([0, 2, 9, 6, 3], [3, 4, 7, 10, 11, 13], {(4, 7), (7, 10), (10, 13)},
         {(3, 11)}, {(3, 11)}),
        ([0, 2, 14, 6, 3], [3, 6, 7, 10, 13, 14], {(3, 6), (7, 10), (10, 13)},
         {(13, 14), (7, 14)}, {(10, 14)}),
    ]
    for starts, outside, threes, after33, after36 in rows:
        covered = {(4*j+d) % 15 for j in starts for d in (0, 8)}
        assert sorted(set(range(15)) - covered) == outside
        pairs = list(combinations(outside, 2))
        assert {(j, k) for j, k in pairs if (k-j) % 15 in (3, 12)} == threes
        sixes = {(j, k) for j, k in pairs if (k-j) % 15 in (6, 9)}
        # Section 60. An isolated vertex, and no triple disjoint from a six.
        assert set(outside) - {v for pair in threes for v in pair}
        for a, b in combinations(threes, 2):
            triple = set(a) | set(b)
            if len(triple) == 3:
                assert all(triple.intersection(pair) for pair in sixes)
        # Sections 53 and 58.
        for choices, expected in ((threes, after33), (sixes, after36)):
            leftovers = {tuple(sorted(set(outside)-set(a)-set(b)))
                         for a, b in product(threes, choices) if not set(a) & set(b)}
            assert leftovers == expected
    first = [{12, 1, 5}, {4, 8, 12}]
    second = [{1, 5, 9}, {8, 12, 1}]
    assert [(a, b) for a, b in product(first, second) if not a & b] == [(first[1], second[0])]


def check_angles():
    a, b, c, d = sp.symbols("a b c d", real=True)
    s, f = sp.sin, sp.cos
    # Section 48, subtract the height product and clear the denominator.
    assert sp.trigsimp(f(c-a)*f(b)-f(a)*f(c-b)-s(c)*s(a-b)) == 0
    # Sections 49–50, the two strict comparisons after clearing denominators.
    assert sp.trigsimp(s(a+d)-s(a)*f(d)-f(a)*s(d)) == 0
    assert sp.trigsimp(f(b)*s(a+d)-s(a)*f(b-d)-f(a+b)*s(d)) == 0
    # Sections 55 and 58.
    assert sp.trigsimp(f(b)*f(a+c)-s(b-a)*s(c)-f(a)*f(b+c)) == 0
    assert sp.trigsimp(f(a+d)-f(a)*f(d)+s(a)*s(d)) == 0


def check_final_cases():
    # Section 72. Verify the forced steps in the last partition.
    def partners(i, d):
        return {(i-d) % 15, (i+d) % 15}

    left = set(range(15)) - {13, 1, 4}
    assert {i for i in left if i % 3 == 1} == {7, 10}
    assert partners(7, 7) & left == {0, 14}
    assert partners(10, 7) & left == {2, 3}
    left -= {7, 14, 10, 3}
    assert {(i, j) for i in left if i % 5 == 0
            for j in partners(i, 7) & left if j % 5 == 2} == {(5, 12)}
    left -= {5, 12}
    for i, j in ((6, 0), (11, 2)):
        assert not partners(i, 7) & left and partners(i, 6) & left == {j}
    assert left - {6, 0, 11, 2} == {8, 9}

    # Section 73. Check the linear identity without choosing any order.
    b, z = sp.symbols("b:5"), sp.symbols("z:5")
    q = [2-b[r]-b[r-1]+z[r] for r in range(5)]
    for r in range(5):
        capacity = q[(r+1) % 5]+q[r-2]+z[r]+z[r-1]
        assert sp.expand(capacity-(4-sum(b)+sum(z)+b[r-1]-z[(r+2) % 5])) == 0
    # Sections 75–76. Derive the contact lists from the angular offsets.
    def slots(start, offsets):
        return {(start+4*d) % 15 for d in offsets}

    assert slots(12, (-1, 1, 2)) == {8, 1, 5}
    assert slots(2, (6, 9)) == {11, 8}
    assert slots(3, (6, 9)) == {9, 12}
    assert slots(3, (-1, 1, 2)) == {14, 7, 11}
    gaps = set(range(15)) - {j+d for j in (0, 3, 6, 9) for d in (0, 1)}
    assert gaps == {2, 5, 8, 11, 12, 13, 14}
    assert {j for j in gaps if j % 5 == 4} == {14}


if __name__ == "__main__":
    check_products()
    check_four_triples()
    check_lists()
    check_nine()
    check_angles()
    check_final_cases()
    print("Verified cyclic products, angle identities, target tables and final residue counts.")
