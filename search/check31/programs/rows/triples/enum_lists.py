"""Exhaustive small configurations for the combinatorial claims, written from the
statements in the notes, not from the modules. Only the score function of the
module is imported at the end, to compare it with my own version."""
import sys, itertools
from itertools import combinations, product
sys.path.insert(0, "../../../../unequal")


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for x in range(n + 1):
        for r in compositions(n - x, k - 1):
            yield (x,) + r


def my_score(sy, sz, m, hy, hz):
    """sizes of the two lists towards the ten, their intersection, membership in H."""
    if hy and hz:
        return max(-2, min(4, 3 * m - 5))
    if hy or hz:
        k = sz if hy else sy          # size of the list that is NOT in H
        return (1 if 2 * m >= k else 0) + (1 if 2 * m > k else 0)
    return 0


def three_lists():
    """All triples of subsets of a set of at most seven points, sizes 3..5.
    H = any set of lists of size four (superset of both choices in the code)."""
    n = cases = 0
    worst = 99
    tight = 0
    for tot in range(3, 8):
        for cells in compositions(tot, 7):       # cell masks 1..7, all points used
            size = [sum(c for m, c in enumerate(cells, 1) if m >> i & 1) for i in range(3)]
            if any(not 3 <= s <= 5 for s in size):
                continue
            inter = {}
            for i, j in combinations(range(3), 2):
                inter[i, j] = sum(c for m, c in enumerate(cells, 1) if m >> i & 1 and m >> j & 1)
            n += 1
            for H in product((0, 1), repeat=3):
                if any(h and s != 4 for h, s in zip(H, size)):
                    continue
                cases += 1
                sc = [my_score(size[i], size[j], inter[i, j], H[i], H[j]) for i, j in combinations(range(3), 2)]
                worst = min(worst, sum(sc))
                tight += sum(sc) == 0 and any(sc)
                assert sum(sc) >= 0, (cells, H, sc)
                # a negative pair must cover seven points (used for the outside version)
                for (i, j), t in zip(combinations(range(3), 2), sc):
                    if t < 0:
                        assert size[i] + size[j] - inter[i, j] == 7
    print("three lists: cell patterns", n, "with H choices", cases, "minimum", worst, "tight", tight)
    # Sharpness of the hypotheses: with eight available points the claim must fail
    bad = 0
    for cells in compositions(8, 7):
        size = [sum(c for m, c in enumerate(cells, 1) if m >> i & 1) for i in range(3)]
        if size != [4, 4, 4]:
            continue
        inter = [sum(c for m, c in enumerate(cells, 1) if m >> i & 1 and m >> j & 1) for i, j in combinations(range(3), 2)]
        bad += sum(max(-2, min(4, 3 * m - 5)) for m in inter) < 0
    print("eight points: failing patterns", bad, "(so at most seven available points are really needed)")


def more_lists():
    """Direct check for 3, 4 and 5 lists in seven points: sums over pairs, and the
    pointwise outside version with v in the seven points or in N_C(i)."""
    pts = range(7)
    subsets = [frozenset(x) for k in (3, 4, 5) for x in combinations(pts, k)]
    count = 0
    first = [frozenset(range(k)) for k in (3, 4, 5)]
    for S1 in first:
        for S2, S3 in combinations(subsets, 2):
            if S1 in (S2, S3):
                continue
            L = [S1, S2, S3]
            for H in product((0, 1), repeat=3):
                if any(h and len(s) != 4 for h, s in zip(H, L)):
                    continue
                pairs = list(combinations(range(3), 2))
                sc = {(i, j): my_score(len(L[i]), len(L[j]), len(L[i] & L[j]), H[i], H[j]) for i, j in pairs}
                assert sum(sc.values()) >= 0
                for v in range(8):   # 7 stands for a point of N_C(i)
                    assert sum(t for (i, j), t in sc.items() if v not in L[i] | L[j]) >= 0
                count += 1
    print("three distinct subsets, outside version:", count)
    return subsets


def compare_module():
    import joint_triples as J
    n = 0
    for restrict in (False, True):
        for d in product(range(3, 6), repeat=2):
            for h in product(range(3, 6), repeat=2):
                for m in range(0, min(d[1], h[1]) + 1):
                    hy = d[1] == 4 and (not restrict or d[0] == 3)
                    hz = h[1] == 4 and (not restrict or h[0] == 3)
                    assert J.score(d, h, m, restrict) == my_score(d[1], h[1], m, hy, hz)
                    n += 1
    print("score function of the module agrees on", n, "inputs")


def four_cycle_sizes():
    """Not a small enumeration: the claim is that the unions of the third-context lists on
    the two sides of a four-cycle y,z in A, i,j in B are disjoint. Proof: every y is
    adjacent to every i, so N_C(y) and N_C(i) are disjoint by triangle freedom."""


def packing():
    """X (size h) and I (size 3) disjoint in a set of ten, T the remaining s=7-h points.
    A mark is a list Y of size 3..5 with Y minus X = T, |Y and X| <= 1, Y disjoint from I.
    Count, for n distinct marks out of the family, the number of (unordered) pairs of marks
    that are 'packed': both contain T, and the remainders are disjoint and at most 1.
    Claim: with charge base 1, linear n, pairs C(n,2): C(n,2) - j n + C(j+1,2) >= 0."""
    for h in (4, 5):
        s = 7 - h
        lists = []
        for r in range(0, 2):
            for extra in combinations(range(h), r):
                if 3 <= s + r <= 5:
                    lists.append(frozenset(extra))
        nmax = len(lists)
        for n in range(nmax + 1):
            for j in (1, 2):
                v = n * (n - 1) // 2 - j * n + j * (j + 1) // 2
                assert v >= 0
        # pairs of distinct marks: |Y \ Z| <= 1 and |Z \ Y| <= 1, intersection = T exactly
        for a, b in combinations(lists, 2):
            assert len(a - b) <= 1 and len(b - a) <= 1 and not a & b
        print("packing h =", h, "possible marks", nmax, "s =", s)


if __name__ == "__main__":
    three_lists()
    more_lists()
    compare_module()
    packing()
