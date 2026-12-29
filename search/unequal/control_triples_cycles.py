"""Check the four-cycle deficit rows by summing labeled four-cycles."""

from itertools import combinations

import control
import joint_triples_cycles
import unequal


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    contexts = named.data.C
    one = sum(gram[i][i] for i in contexts[0])
    count = 0
    for o, row in joint_triples_cycles.rows(s):
        direct = 0
        for ai, bi, ci in orders[o]:
            a, b, c = (contexts[k] for k in (ai, bi, ci))
            for y, z in combinations(a, 2):
                common = [v for v in b if gram[v][y] and gram[v][z]]
                for i, j in combinations(common, 2):
                    count += 1
                    for k in c:
                        left = gram[k][y] or gram[k][z]
                        right = gram[k][i] or gram[k][j]
                        assert not (left and right)
                        if not (left or right):
                            direct += 10 * one - 90 * gram[k][k]
        actual = sum(values[j] * m for j, m in row.items())
        assert direct * values[0] == actual * one * len(orders[o]) >= 0
    print(sizes, count, "labeled four-cycles across the tested orders")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
