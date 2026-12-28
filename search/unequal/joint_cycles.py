"""Incidences of four-cycles with pairs sharing three neighbors on both sides.

Requires all five checks in joint_cert.py on the degree 3,4 model.
"""

from math import comb
from joint_population import rows
from joint_cert import A, C
from unequal import total


def apply(s):
    if s.context_sizes != A or any(
        k not in (3, 4) for v in s.views.values() for p in v.rows(0) for k in p.degree()
    ):
        raise ValueError("Requires the 3,4 model at 31")

    def pairs(o, fun):
        return comb(o[0], 2) * total(fun(p) * p.r for p in s.views[o].rows(0))

    def good(p):
        return p.counts[1][2] == p.counts[2][2] == 3

    def square(p):
        return comb(p.counts[1][2], 2)

    G = 2 * pairs(A, good)
    I = 2 * pairs(A, lambda p: good(p) and p.degree() != (4, 4))
    J = pairs(C, good)
    S = pairs(A, square)
    H = pairs(C, square)
    gram, centre = rows(s)
    labels = sorted({i for i, j in centre})
    q = [(i, 0) for i in labels if i[0] < 2 and i[1] == (4, 4)]
    a = total(gram[None, k] for k in q)
    s.pos.extend(
        [
            3 * s.one - a,
            3 * S - 7 * G,
            S - 3 * G + 2 * s.one,
            3 * S - 9 * G + 3 * s.one + a,
            2 * I - 3 * G + S,
            2 * H - G - 6 * J,
        ]
    )
    for i in labels:
        for mark in range(2):
            s.pos.append(3 * gram[None, (i, mark)] - total(gram[(i, mark), k] for k in q))
    s.pos.append(3 * a - total(gram[j, k] for j in q for k in q))
    s.dedup()
