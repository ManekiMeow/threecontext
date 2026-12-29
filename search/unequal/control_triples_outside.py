"""Check the outside-deficit cut separately at each marked C event."""

from itertools import combinations

import control
import joint_triples_outside
import unequal


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    contexts = named.data.C
    one = sum(gram[i][i] for i in contexts[0])
    count = 0
    for o, restrict, row in joint_triples_outside.rows(s):
        direct = 0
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
                for v in c:
                    score = 0
                    count += 1
                    for y, z in combinations((u for u in n if v not in lists[u]), 2):
                        m = len(lists[y] & lists[z])
                        if y in chosen and z in chosen:
                            score += (-2, -2, 1, 4, 4)[m]
                        elif y in chosen or z in chosen:
                            k = len(lists[z if y in chosen else y])
                            score += 1 if 2 * m == k else 2 if 2 * m > k else 0
                    if len(n) == 2 or sum(bool(gram[i][j]) for j in c) < 3:
                        score += (len(n) - 1) * len(n & chosen)
                    assert score >= 0
                    direct += score * (10 * one - 90 * gram[v][v])
        actual = sum(values[j] * m for j, m in row.items())
        assert direct * values[0] == actual * one * len(orders[o]) >= 0
    print(sizes, count, "scores across centers, marked events, orders and selections")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.asymmetric_h33, control.refined_h33:
        check(*case())
