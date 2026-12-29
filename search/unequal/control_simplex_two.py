"""Direct exact checks of the simplex row sums and new Grams."""

from collections import defaultdict
from fractions import Fraction as Q
from math import lcm

import joint_scatter
import joint_simplex
import joint_simplex_two
from control import asymmetric_h33, h33, observe, refined_h33
from control_full import instance
from control_joint import verify
from control_scatter import physical
from control_simplex import direct


def physical_matrices(data, orders, extra):
    G, E = data.G, data.E
    result = defaultdict(Q)
    for o, perms in orders.items():
        factor = Q(100, G[-1][-1] * len(perms) * o[0])
        for perm in perms:
            A, B, C = [set(data.C[i]) for i in perm]
            for x in A:
                S, T = E[x] & B, E[x] & C
                d = len(S), len(T)
                unseen = C - T
                assert all(E[z] & S for z in unseen)

                def project(indices, L):
                    return {
                        i: sum(Q(a * G[j][i], G[i][i]) for j, a in L.items())
                        for i in indices
                    }

                def vec(v, A=A, S=S, T=T, C=C, x=x, unseen=unseen):
                    if v == 0:
                        return {i: 1 for i in A - {x}}
                    if v == 2:
                        return {b: 1 for b in S} | {x: -1}
                    if v == "T":
                        return {c: 1 for c in T} | {x: -1}
                    if v == "AT":
                        return project(A - {x}, {c: 1 for c in T})
                    if v == "ACS":
                        return project(A, project(C, {b: 1 for b in S}))
                    side, h, j = v
                    I = {a for a in (unseen if side else A - {x}) if len(E[a] & S) == h}
                    return project(I, {b: 1 for b in S}) if j else {i: 1 for i in I}

                for mark in ("extended", "projected"):
                    key = o, d, mark
                    vectors = [vec(v) for v in extra[key][0]]
                    for i, u in enumerate(vectors):
                        for j, z in enumerate(vectors):
                            result[key, i, j] += factor * sum(
                                c * e * G[a][b]
                                for a, c in u.items()
                                for b, e in z.items()
                            )
    return result


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    _, orders, _ = observe(sizes, gram)
    old = len(s.ids)
    joint_scatter.apply(s, flow=True)
    joint_simplex.apply(s, paths=False)
    joint_simplex_two.apply(s, paths=False)
    blocks = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, blocks)
    cells = physical(data, orders)
    _, forms = direct(data, blocks)
    entries = physical_matrices(data, orders, extra)
    for name, i in s.ids.items():
        if i < old:
            continue
        if name[0] == "scatter":
            v = cells[name[1:-1]][5]
        else:
            assert name[0] == "simplex"
            v = forms[name]
        values[i] = values[0] * v
    den = lcm(*(x.denominator for x in values.values()))
    exact = {i: int(v * den) for i, v in values.items()}
    for key, (_, block) in extra.items():
        for i, line in enumerate(block):
            for j, row in enumerate(line):
                got = sum(exact[k] * c for k, c in row.items())
                wanted = entries[key, i, j] * exact[0]
                assert got == wanted, (key, i, j, got, wanted)
    print(sizes, len(extra), "projection matrices", len(entries), "entries", flush=True)
    verify(s, exact)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
