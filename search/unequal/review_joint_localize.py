"""Check the root-local coordinate bounds on H33 and its two labelled refinements.

Run python -B -S review_joint_localize.py from search/unequal.
Only compatible families are built, with the actual degrees of each example.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations

import control
import control_full
import joint_five
import joint_scatter
import joint_simplex
import joint_simplex_energy
import joint_simplex_two


def marks(data):
    """Frequencies and direct supplementary coordinates at fixed ordered degrees."""
    G = data.G
    scale = G[-1][-1]
    ctx = list(map(set, data.C))
    p = [Q(G[k][k], scale) for k in range(len(G) - 1)]
    counts = defaultdict(int)
    out = defaultdict(Q)
    for order in permutations(ctx):
        counts[tuple(map(len, order))] += 1
    for A, B, C in permutations(ctx):
        o = tuple(map(len, (A, B, C)))
        for i in A:
            R, T = B & data.E[i], C & data.E[i]
            d = len(R), len(T)
            fac = Q(1, counts[o] * len(A))
            out["frequency", o, d] += fac
            # Coefficients of P_B f_i on the unnormalized basis f_b.
            V = {b: Q(G[b][i], G[b][b]) for b in R}
            groups = defaultdict(set)
            for s, U in enumerate((A - {i}, C)):
                for j in U:
                    h = len(R & data.E[j])
                    if h:
                        groups[s, h].add(j)
            coef = {y: Q(sum(G[b][y] for b in R), G[y][y]) for U in groups.values() for y in U}
            for (s, h), group in groups.items():
                out["simplex", o, d, s, h, "norm"] += (
                    10 * fac * sum(p[y] * coef[y] ** 2 for y in group)
                )
                out["simplex", o, d, s, h, "energy"] += (
                    10 * fac * sum(Q(G[b][y] ** 2, scale * G[y][y]) for y in group for b in R)
                )
                out["simplex_energy", o, d, (s, h), "U"] += (
                    10 * fac * sum(Q(G[b][y], scale) * V[b] * coef[y] for b in R for y in group)
                )
                if s:
                    continue
                for (other, k), U in groups.items():
                    if not other or h + k > d[0]:
                        continue
                    for u, v in ((0, 0), (0, 1), (1, 0), (1, 1)):
                        out["simplex", o, d, h, k, u, v] += (
                            10
                            * fac
                            * sum(
                                Q(G[y][z], scale) * coef[y] ** u * coef[z] ** v
                                for y in group
                                for z in U
                            )
                        )
            groups["x"] = {i}
            for b in R:
                X = Q(10 * G[i][b], scale)
                out["rect_mix", o, d] += fac * 10 * p[b] * X
                q = {y: Q(G[b][y] ** 2, G[y][y] * G[b][b]) for y in data.E[b]}
                for g, U in groups.items():
                    out["simplex_energy", o, d, g, "D"] += fac * X * sum(q.get(y, 0) for y in U)
                for k, U in enumerate((A, C)):
                    out["simplex_energy", o, d, k, "Z"] += (
                        fac * 10 * p[i] * q[i] * sum(q.get(y, 0) for y in U)
                    )
    return out


def check(sizes, matrix):
    data, s, coords = control_full.instance(sizes, matrix)
    values = {i: Q(v, coords[0]) for i, v in coords.items()}
    joint_scatter.apply(s, flow=True)
    base = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, base)
    joint_simplex_energy.apply(s, base, extra, force_mass=True)
    direct = marks(data)
    expected = []
    families = defaultdict(int)
    for key, j in s.ids.items():
        tag = key[0]
        if key[:2] == ("spectral", "word"):
            o, d = key[2:4]
            cap = 1
        elif tag in ("inc_A", "simplex", "simplex_energy", "rect_mix"):
            o, d = key[1:3]
            cap = 1 if tag == "inc_A" else 4 if tag == "rect_mix" else 10
            if tag != "inc_A":
                assert key in direct, key
                values[j] = direct[key]
        else:
            continue
        families[tag] += 1
        upper = cap * direct["frequency", o, d]
        expected.extend((upper + values[j], upper - values[j]))
    assert len(families) == 5
    k = len(s.pos)
    joint_five.localize(s)
    actual = [sum(v * values[j] for j, v in row.items()) for row in s.pos[k:]]
    assert actual == expected and min(actual) >= 0
    print(sizes, len(actual), "localized rows passed", dict(families), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
