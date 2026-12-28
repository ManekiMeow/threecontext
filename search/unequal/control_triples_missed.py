"""Direct counts of cycles and missed vertices on real and formal controls."""

from fractions import Fraction
from itertools import combinations

import control
import joint_triples_missed as missed
import review_joint
import unequal


def check(s, orders, N, t, val):
    count = 0
    for o, r in missed.rows(s):
        m = max(len(N[i] & A) for A, B, C in orders[o] for i in B)
        direct = 0
        for A, B, C in orders[o]:
            for v in C:
                X, Y = A - N[v], B - N[v]
                n = sum(1 for x, y in combinations(X, 2) for _ in combinations(N[x] & N[y] & Y, 2))
                count += n
                D = 10 - 9 * t[v]
                assert D >= 0
                direct += (1280 * D - 20) * n
                if 3 in (len(N[v] & A), len(N[v] & B)):
                    assert 64 * D >= 1
                    continue
                bound = 0
                for x in X:
                    for i, j in combinations(N[x] & Y, 2):
                        k = min(m - 1, len(X) - 1)
                        assert len(N[i] & N[j] & X) - 1 <= k
                        bound += k
                assert bound >= 2 * n
                direct += 9 * t[v] * bound
        assert val(r) * len(orders[o]) == direct >= 0, o
    print(s.context_sizes, count, "missed events counted with multiplicity")


def real(case):
    sizes, G = case()
    named, orders, records = control.observe(sizes, G)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)

    def val(f):
        return Fraction(sum(values[i] * x for i, x in f.items()), values[0])

    data = named.data
    physical = {o: [tuple(set(data.C[j]) for j in w) for w in rows] for o, rows in orders.items()}
    norm = sum(G[j][j] for j in data.C[0])
    t = [Fraction(10 * G[j][j], norm) for j in range(len(G))]
    check(s, physical, data.E, t, val)


def formal():
    d = review_joint.Check()
    d.run()
    check(d.s, review_joint.orders, review_joint.N, [10 * t for t in review_joint.p], d.val)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        real(case)
    formal()
