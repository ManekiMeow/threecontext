"""Direct checks of both six-column slot matrices."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import lcm

import control
import control_full
import control_scatter
import joint_scatter
import joint_simplex
import joint_simplex_energy
import joint_simplex_two
import review_joint_frame
import review_joint_localize
from review_joint import N, P, f, orders
from review_joint_columns import Audit, accum, gram


def formal():
    d = Audit()
    d.run()
    d.rectangles()
    d.simplex()
    out = review_joint_frame.apply(d.s)
    for (o, deg), (G, F) in out.items():
        expected = defaultdict(Q)
        for a, b, c, i in d.roots[o, deg]:
            for j, k in combinations(N[i] & b, 2):
                vecs = []
                for D in (b, a, c):
                    for y in (f[j] - f[k], P([j], f[i]) - P([k], f[i])):
                        vecs.append(P(D, y) - P([31], y))
                accum(expected, gram(dict(enumerate(vecs))), Q(100, len(orders[o]) * len(a)))
        d.compare("slot", range(6), G, expected)
        lifted = {(u, v): x * (41 * (u // 2 == v // 2) - 20) for (u, v), x in expected.items()}
        d.compare("slot frame", range(6), F, lifted)
    print(d.s.context_sizes, 72 * len(out), "formal entries checked", flush=True)


def positive(sizes, gram):
    from itertools import permutations

    import review_joint_defect

    data, s, coords = control_full.instance(sizes, gram)
    values = {i: Q(v, coords[0]) for i, v in coords.items()}
    joint_scatter.apply(s, flow=True)
    base = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, base)
    joint_simplex_energy.apply(s, base, extra, force_mass=True)
    direct = review_joint_localize.marks(data)
    labels = defaultdict(list)
    for order in permutations(range(3)):
        labels[tuple(sizes[k] for k in order)].append(order)
    cells = control_scatter.physical(data, labels)
    for key, i in s.ids.items():
        if key[0] == "scatter":
            values[i] = cells[key[1:-1]][5]
        if key in direct:
            values[i] = direct[key]

    def val(row):
        return sum(values[j] * k for j, k in row.items() if k)

    out = review_joint_frame.apply(s, base)
    assert out == review_joint_frame.apply(s)
    for (o, d), (G, F) in out.items():
        for block in (G, F):
            M = [[val(row) for row in line] for line in block]
            den = lcm(*(q.denominator for line in M for q in line))
            control.psd_rank([[int(z * den) for z in line] for line in M])
        old = review_joint_defect.defect(s, o, d)[0][0]
        for u, v in ((0, 0), (0, 1), (1, 1)):
            pair = sum(
                a * b * val(G[2 * k + u][2 * l + v])
                for k, a in enumerate((-1, 2, 2))
                for l, b in enumerate((-1, 2, 2))
            )
            assert pair == val(old[u][v])
    print(sizes, 2 * len(out), "PSD blocks and defect compressions", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    formal()
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        positive(*case())
