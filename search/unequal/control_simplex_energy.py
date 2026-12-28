"""Direct weighted and tensor checks for joint_simplex_energy.py."""

from collections import defaultdict
from fractions import Fraction as Q
from math import lcm

import joint_scatter
import joint_simplex
import joint_simplex_energy
import joint_simplex_two
from control import asymmetric_h33, h33, observe, refined_h33
from control_full import instance
from control_joint import verify
from control_scatter import physical
from control_simplex import direct


def physical_matrices(data, orders, extra):
    G, E = data.G, data.E
    result = defaultdict(Q)
    forms = defaultdict(Q)
    for o, perms in orders.items():
        factor = Q(10, G[-1][-1] * len(perms) * o[0])
        for perm in perms:
            A, B, C = [set(data.C[i]) for i in perm]
            for x in A:
                S, T = E[x] & B, E[x] & C
                d = len(S), len(T)
                rows, values = point(G, E, extra, o, d, A, B, C, S, T, x)
                for k, v in rows.items():
                    result[k] += factor * v
                for k, v in values.items():
                    forms[k] += factor * v
    return result, forms


def point(G, E, extra, o, d, A, B, C, S, T, x):
    m = len(S)
    result = defaultdict(Q)
    forms = {}

    def project(I, L):
        return {i: sum(Q(a * G[j][i], G[i][i]) for j, a in L.items()) for i in I}

    def z(i, b):
        return Q(G[i][b] ** 2, G[i][i] * G[b][b])

    groups = defaultdict(set)
    for t, J in enumerate([A - {x}, C]):
        for i in J:
            h = len(S & E[i])
            if h:
                groups[t, h].add(i)
    labels, _ = extra[o, d, "weighted"]

    def dot(u, v):
        return sum(a * b * G[i][j] for i, a in u.items() for j, b in v.items())

    R = {b: 1 for b in S}
    H = project(S, {x: 1})
    marks = {g: {b: 0 for b in S} for g in labels[1:]}
    for b in S:
        marks["x"][b] = z(x, b)
        for g, I in groups.items():
            marks[g][b] = sum(z(i, b) for i in I)
        marks["rest"][b] = 1 - sum(row[b] for row in marks.values())
        assert marks["rest"][b] >= 0
    key = o, d, "weighted"
    result[key, 0, 0] = m * dot(H, H)
    for i, g in enumerate(labels[1:], 1):
        a = sum(marks[g][b] * G[x][b] for b in S)
        result[key, 0, i] = result[key, i, 0] = m * a
        result[key, i, i] = m * sum(marks[g][b] * G[b][b] for b in S)
        forms["simplex_energy", o, d, g, "D"] = a
        if isinstance(g, tuple):
            forms["simplex_energy", o, d, g, "U"] = dot(H, project(groups[g], R))

    key = o, d, "edges"
    factor = Q(G[-1][-1], 10)
    Z = {b: z(x, b) for b in S}
    X = {b: G[x][b] / factor for b in S}
    t = {b: G[b][b] / factor for b in S}
    forms["rect_mix", o, d] = factor * sum(X[b] * t[b] for b in S)
    marks = {"z": Z, "X": X, "t": t}
    labels = extra[key][0]
    for i, l in enumerate(labels):
        for j, r in enumerate(labels):
            u, v = marks[l], marks[r]
            result[key, i, j] = factor * sum(
                (u[b] - u[c]) * (v[b] - v[c]) for b in S for c in S if b < c
            )

    if m > 1:
        key = o, d, "coupled"
        labels, _ = extra[key]
        den = lcm(*range(1, m + 1))

        def tensor(v):
            if v == "H":
                return {(b, b): H[b] for b in S}
            if v == "J":
                return {(x, b): Q(G[x][b], G[x][x]) for b in S}
            if v == 2:
                return {(b, b): 1 for b in S} | {
                    (x, b): -Q(G[x][b], G[x][x]) for b in S
                }
            t, h, r = v
            return {
                (i, b): Q(G[i][b], G[i][i]) if r else Q(1, h)
                for i in groups[t, h]
                for b in S & E[i]
            }

        rows = [tensor(v) for v in labels]
        for i, left in enumerate(rows):
            for j, right in enumerate(rows[: i + 1]):
                value = den * sum(
                    a * b * G[l][r] * (m * int(y == z) - 1)
                    for (l, y), a in left.items()
                    for (r, z), b in right.items()
                )
                result[key, i, j] = result[key, j, i] = value

        for i, D in enumerate([A, C]):
            forms["simplex_energy", o, d, i, "Z"] = sum(
                G[x][x] * z(x, b) * sum(z(y, b) for y in E[b] & D) for b in S
            )
        key = o, d, "labels"
        labels2, _ = extra[key]

        def special(v):
            if v in ("AH", "CH"):
                I = A if v == "AH" else C
                return {(i, b): H[b] * Q(G[i][b], G[i][i]) for b in S for i in E[b] & I}
            if v in ("H", "J", 2):
                return tensor(v)
            side = int(v[0] == "C")
            w = {}
            for i, label in enumerate(labels):
                if i >= 3 and label[0] == side and label[2] == int(v[1]):
                    w.update(rows[i])
            return w

        cols = [special(v) for v in labels2]
        for i, left in enumerate(cols):
            for j, right in enumerate(cols[: i + 1]):
                value = den * sum(
                    a * b * G[l][r] * (m * int(y == z) - 1)
                    for (l, y), a in left.items()
                    for (r, z), b in right.items()
                )
                result[key, i, j] = result[key, j, i] = value

    def plain(v):
        if v == "x":
            return {x: 1}
        if v == "PBx":
            return H
        if v == "CPBx":
            return project(C, H)
        if v == 0:
            return {i: 1 for i in A - {x}}
        if v == 2:
            return R | {x: -1}
        if v == "T":
            return {c: 1 for c in T} | {x: -1}
        if v == "AT":
            return project(A - {x}, {c: 1 for c in T})
        if v == "ACS":
            return project(A, project(C, R))
        t, h, r = v
        return project(groups[t, h], R) if r else {i: 1 for i in groups[t, h]}

    for mark in ("extended", "projected", "C"):
        key = o, d, mark
        vectors = [plain(v) for v in extra[key][0]]
        if mark == "projected":
            vectors[0] = project(A, H)
        for i, u in enumerate(vectors):
            for j, v in enumerate(vectors[: i + 1]):
                result[key, i, j] = result[key, j, i] = 10 * dot(u, v)
    return result, forms


def check(sizes, gram, *, force_mass=True):
    data, s, values = instance(sizes, gram)
    _, orders, _ = observe(sizes, gram)
    old = len(s.ids)
    joint_scatter.apply(s, flow=True)
    blocks = joint_simplex.apply(s)
    first = joint_simplex_two.apply(s, blocks)
    start = len(s.ids)
    extra = joint_simplex_energy.apply(s, blocks, first, force_mass=force_mass)
    cells = physical(data, orders)
    _, forms = direct(data, blocks)
    entries, vals = physical_matrices(data, orders, extra)
    for name, i in s.ids.items():
        if i < old:
            continue
        if name[0] == "scatter":
            v = cells[name[1:-1]][5]
        elif name[0] == "simplex":
            v = forms[name]
        else:
            assert name[0] in ("simplex_energy", "rect_mix")
            v = vals[name]
        assert abs(v) <= 10
        values[i] = values[0] * v
    den = lcm(*(x.denominator for x in values.values()))
    exact = {i: int(v * den) for i, v in values.items()}
    for key, (_, block) in extra.items():
        for i, line in enumerate(block):
            for j, row in enumerate(line):
                got = sum(exact[k] * c for k, c in row.items())
                wanted = entries[key, i, j] * exact[0]
                assert got == wanted, (key, i, j, got, wanted)
    print(
        sizes,
        len(extra),
        "energy matrices",
        len(entries),
        "entries",
        len(s.ids) - start,
        "new coordinates",
        flush=True,
    )
    verify(s, exact)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
