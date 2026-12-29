"""Direct integer controls for root-marked two-edge paths."""

from math import lcm

import control
import joint_triples_stars
import unequal


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    contexts = named.data.C
    one = sum(gram[i][i] for i in contexts[0])
    den = lcm(*(gram[i][i] for i in range(len(gram))))
    count = 0
    for (o, d, tag, path), left, right in joint_triples_stars.sides(s):
        direct = 0
        for ai, bi, ci in orders[o]:
            a, b, c = (contexts[k] for k in (ai, bi, ci))
            for i in a:
                nb = [y for y in b if gram[i][y]]
                nc = [z for z in c if gram[i][z]]
                if (len(nb), len(nc)) != d:
                    continue
                if tag == "projected":
                    weight = sum(gram[i][z] ** 2 * (den // gram[z][z]) for z in c)
                else:
                    weight = den * sum(gram[z][z] for z in (nb if tag == 1 else nc))
                for y in nb:
                    for z in a if path == "ABA" else c:
                        if i != z and gram[y][z]:
                            if tag == "PC":
                                weight = sum(
                                    gram[i][u] * gram[u][z] * (den // gram[u][u]) for u in c
                                )
                            elif tag in ("SB", "SC"):
                                weight = den * sum(gram[u][z] for u in (nb if tag == "SB" else nc))
                            direct += 10 * weight
        for row in (left, right):
            actual = sum(values[j] * m for j, m in row.items())
            assert direct * values[0] == actual * den * one * len(orders[o]) * o[0], (
                o,
                d,
                tag,
                path,
            )
            count += 1
    print(sizes, count, "marked path sums checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
