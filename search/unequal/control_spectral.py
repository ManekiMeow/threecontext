"""Rebuild spectral coordinates from the labelled H33 Gram and two refinements.

Run python3 -B -S control_spectral.py with assertions enabled.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache

import joint_density
import joint_spectral
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    refined_h33,
    second_projections,
)
from control_joint import assignment_joint_density, verify
from unequal import build


def accum(data, orders, required_words):
    """Sum exact integrands independently at every physical orientation."""
    G, E = data.G, data.E
    D, L = G[-1][-1], data.L
    m = G[-1]
    # Form S f_i directly in the f basis plus the state, denominator L D.
    Sf = [
        [(j, 2 * G[i][j] * (L // m[j]) * D) for j in E[i]]
        + [(i, -L * D), (-1, -3 * L * m[i])]
        for i in range(len(E))
    ]

    def charge(i, j):
        num = sum(x * y * G[h][k] for h, x in Sf[i] for k, y in Sf[j])
        return Q(num, (L * D) ** 2)

    for i in range(len(E)):
        assert charge(i, i) == m[i] * (1 - 9 * Q(m[i], D))

    result = defaultdict(Q)
    for o, permutations in orders.items():
        for perm in permutations:
            A, B, C = ctx = tuple(data.C[j] for j in perm)
            coords = dict(zip("abc", ctx))
            for i in A:
                d = len(E[i].intersection(B)), len(E[i].intersection(C))

                @cache
                def project(u, i=i, coords=coords):
                    # R[j] = L^len(u) D <f_j, u f_i> in exact integer arithmetic.
                    if not u:
                        return G[i]
                    v = project(u[1:])
                    coefficients = [
                        (j, v[j] * (L // m[j])) for j in coords[u[0]] if v[j]
                    ]
                    return [sum(row[j] * x for j, x in coefficients) for row in G]

                def at(j, u):
                    return Q(project(u)[j], L ** len(u))

                def word(u, i=i):
                    return at(i, u) / m[i]

                for u in required_words[o, d]:
                    result["word", o, d, u] += word(u)

                def mass(group, i=i):
                    return Q(10 * sum(m[j] for j in group if j in E[i]), D)

                t = Q(10 * m[i], D)
                M, N = mass(B), mass(C)
                q, qp = word("b"), word("c")
                k, path = 0, 0
                for dest, group in enumerate((A, B)):
                    for j in group:
                        if i == j or j in E[i]:
                            continue

                        def counts(Y, i=i, j=j):
                            x = E[i].intersection(Y)
                            y = E[j].intersection(Y)
                            return len(x - y), len(y - x), len(x & y)

                        cells = tuple(counts(Y) for Y in ctx)

                        def add(name, value, side=-1, prefix=(dest, o, cells)):
                            result["pair", name, *prefix, side] += value

                        den = m[i] * m[j]
                        add("product", t * Q(5 * m[j], D))
                        x, y = at(j, "b"), at(j, "c")
                        if dest:
                            add("norm", y**2 / den, 0)
                            continue
                        z = charge(i, j)
                        for side, v in enumerate((x, y)):
                            add("norm", v**2 / den, side)
                            add("path_mix", v * z / den, side)
                        add("mix", x * y / den)
                        add("path_norm", z**2 / den)
                        k += x * z / den
                        path += z**2 / den
                values = {
                    "r": 1,
                    "t": t,
                    "q": q,
                    "w": t * q,
                    "m": M,
                    "y": t * M,
                    "K": word("bab"),
                    "U": word("bac"),
                    "C": word("bcb"),
                    "diag": q**2,
                    "diag_mix": q * qp,
                    "X": word("bcbc"),
                    "k": k,
                    "B": path,
                    "qm": q * M,
                    "qm_other": q * N,
                    "mass2": M**2,
                    "mass_mix": M * N,
                }
                for name, val in values.items():
                    result["root", name, o, d] += val
                project.cache_clear()
    return result


def spectral_values(named, orders, bank, unit=None):
    """Exact assignments for all spectral coordinates in bank at the requested scale."""
    data = named.data
    if unit is None:
        unit = len(bank.aut) * data.one * data.L**2 * data.G[-1][-1] ** 2
    wanted = defaultdict(set)
    for name in bank.ids:
        if name[:2] == ("spectral", "word"):
            _, _, o, d, u = name
            wanted[o, d].add(u)
    sums = accum(data, orders, wanted)
    values = {}
    for name, idx in bank.ids.items():
        if name[0] != "spectral":
            continue
        if name[1] == "word":
            o, count = name[2], 1
        elif name[1] == "root":
            o, count = name[3], joint_spectral.SCALE[name[2]]
        else:
            assert name[1] == "pair"
            o = name[4]
            count = o[1] if name[3] else o[0] - 1
        val = Q(sums[name[1:]], len(orders[o]) * o[0] * count)
        assert abs(val) <= 1, (name, val)
        value = unit * val
        assert value.denominator == 1, (name, value)
        values[idx] = int(value)
    return values


def check_frame(data, bank, values):
    """Power traces from an integer matrix similar to the unit event Gram."""
    G, L = data.G, data.L
    N = sum(data.sizes)
    # K is L times the event Gram in an unnormalized basis.
    K = [[x * (L // G[i][i]) for x in G[i][:-1]] for i in range(N)]
    B = [
        [(j, 2 * x - (3 * L if i == j else 0)) for j, x in enumerate(row) if x]
        for i, row in enumerate(K)
    ]
    expected = Q(0)
    W = K
    for j, w in enumerate(joint_spectral.FRAME_POLYNOMIAL):
        tr = Q(sum(W[i][i] for i in range(N)), L ** (j + 1))
        expected += w * (tr - 3 ** (j + 1))
        W = [[sum(x * W[k][i] for k, x in row) for i in range(N)] for row in B]
    expression = joint_spectral.frame_trace(bank, joint_spectral.FRAME_POLYNOMIAL)
    assert sum(c * values[k] for k, c in expression.items()) == 2 * values[0] * expected


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    matrices = second_projections(data, orders, s)
    values, _ = assignment(named, orders, s, matrices)
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    joint_density.apply(s)
    joint_spectral.apply(s)
    joint_spectral.rank_cut(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s, values[0]))
    check_frame(data, s, values)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
