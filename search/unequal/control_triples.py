"""Integer controls for joint_triples, including local scores and bad centers."""

from itertools import combinations, product
from math import comb

import control
import joint_triples
import unequal


def local():
    # The eight membership counts on the at most seven available C points.
    # Pad the complement with unused points to make the total seven.
    tested = 0

    def cells(n, k):
        if k == 1:
            yield (n,)
            return
        for j in range(n + 1):
            for rest in cells(n - j, k - 1):
                yield (j, *rest)

    for counts in cells(7, 8):

        def size(mask, counts=counts):
            return sum(n for j, n in enumerate(counts) if j & mask == mask)

        for ds in product((3, 4), repeat=3):
            degree = [(ds[j], size(1 << j)) for j in range(3)]
            value = sum(
                joint_triples.score(degree[j], degree[k], size((1 << j) | (1 << k)), True)
                for j, k in combinations(range(3), 2)
            )
            assert value >= 0
            tested += 1
    print(tested, "local score checks")


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    contexts = named.data.C
    one = sum(gram[i][i] for i in contexts[0])
    count = 0
    for o, restrict, freq, deficit in joint_triples.rows(s):
        direct = [0, 0]
        for ai, bi, ci in orders[o]:
            a, b, c = (contexts[k] for k in (ai, bi, ci))
            lists = {y: {k for k in c if gram[y][k]} for y in a}
            chosen = {
                y
                for y in a
                if len(lists[y]) == 4 and (not restrict or sum(bool(gram[y][i]) for i in b) == 3)
            }
            for i in b:
                n = {y for y in a if gram[i][y]}
                score = 0
                for y, z in combinations(n, 2):
                    m = len(lists[y] & lists[z])
                    if y in chosen and z in chosen:
                        score += (-2, -2, 1, 4, 4)[m]
                    elif y in chosen or z in chosen:
                        k = len(lists[z if y in chosen else y])
                        score += 1 if 2 * m == k else 2 if 2 * m > k else 0
                if len(n) == 2 or sum(bool(gram[i][j]) for j in c) < 3:
                    score += (len(n) - 1) * len(n & chosen)
                assert score >= 0
                count += comb(len(n), 3)
                direct[0] += score * one
                direct[1] += score * (10 * one - 90 * gram[i][i])
        for expected, row in zip(direct, (freq, deficit)):
            actual = sum(values[j] * m for j, m in row.items())
            assert expected * values[0] == actual * one * len(orders[o]) >= 0
    print(sizes, count, "triples across the tested orders and selections")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    local()
    for case in control.asymmetric_h33, control.refined_h33:
        check(*case())
