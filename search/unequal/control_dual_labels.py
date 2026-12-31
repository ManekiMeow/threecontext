"""Reconstruct every matrix entry by direct tensor products on H33 controls."""

from math import lcm

import control
import control_simplex as cs
import joint_dual_labels as dual


def direct(data, orders, o, d, missed, p, q, refine, keys, mode):
    G, N = data.G, data.E
    den = lcm(*range(1, o[1] + 1))
    scale = data.L**2 * den
    unit = G[-1][-1] * scale**2
    m = o[1] - d[0] if missed else d[0]

    def F(I):
        return {i: scale for i in I}

    def project(I, v):
        out = {}
        for j in I:
            num = sum(G[j][i] * u for i, u in v.items())
            assert num % G[j][j] == 0
            if num:
                out[j] = num // G[j][j]
        return out

    def inner(v, w):
        return sum(
            u
            * t
            * G[y][z]
            * (int(i == j) if i is None or j is None else m * int(i == j) - 1)
            for (y, i), u in v.items()
            for (z, j), t in w.items()
        )

    size = 10 + len(keys) + (mode == "base")
    out = [[0 for _ in range(size)] for _ in range(size)]
    for order in orders[o]:
        A, B, T = (set(data.C[i]) for i in order)
        for x in A:
            W, Y = N[x] & B, N[x] & T
            if (len(W), len(Y)) != d:
                continue
            S = B - W if missed else W
            assert len(S) == m
            psi, f, u, v = F([data.state]), F([x]), F(W), F(Y)
            r, t = project(B, f), project(T, f)
            full = [psi, f, u, v, r, t, project(T, u), project(B, v), project(T, r)]
            cols = [{(i, None): w for i, w in vec.items()} for vec in full]
            for vec in (F(S), project(B, v) if missed else r):
                assert set(vec) <= S
                cols.append({(b, b): w for b, w in vec.items()})
            if mode != "base":
                cols.pop()
                for y in Y if missed else [x]:
                    mask = S & N[y]
                    for b in mask:
                        cols[9][y, b] = scale // len(mask) - scale * G[y][b] // G[y][y]
            partner = {k: {} for k in keys}
            for side, group in enumerate((A - {x}, T)):
                D, M = (p, q) if side else (q, p)
                for y in group:
                    mask = S & N[y]
                    h = len(mask)
                    if not h:
                        continue
                    key = (side, h, len((B - S) & N[y])) if refine else (side, h)
                    partner[key][y, None] = scale * h * D
                    center = scale * sum(G[y][b] for b in mask) // (h * G[y][y])
                    for b in mask:
                        if mode == "centered":
                            cols[9][y, b] = center - scale * G[y][b] // G[y][y]
                        partner[key][y, b] = scale * M
            cols.extend(partner[k] for k in keys)
            for i, u in enumerate(cols):
                for j, v in enumerate(cols):
                    out[i][j] += 10 * inner(u, v)
    control.psd_rank(out)
    return out, unit * o[0] * len(orders[o])


def check(sizes, gram):
    data, s, values = cs.instance(sizes, gram)
    _, orders, _ = control.observe(sizes, gram)
    old = len(s.ids)
    cs.joint_scatter.apply(s, flow=True)
    blocks = cs.joint_simplex.apply(s)
    cells = cs.physical(data, orders)
    _, forms = cs.direct(data, blocks)
    for name, i in s.ids.items():
        if i >= old:
            v = cells[name[1:-1]][5] if name[0] == "scatter" else forms[name]
            values[i] = values[0] * v
    den = lcm(*(x.denominator for x in values.values()))
    values = {i: int(den * x) for i, x in values.items()}
    count = entries = 0
    for o, v in s.views.items():
        for d in sorted({t.degree() for t in v.rows(0)}):
            for missed in (False, True):
                edges = [
                    t for t in s.views[o[0], o[2], o[1]].rows(1, d[::-1]) if t.edges
                ]
                div = lcm(*(t.degree(1)[1] for t in edges)) if missed else d[0]
                for p, q, refine in [(1, 2, False), (3, 4, True)]:
                    tests = [
                        ("base", 1, dual.block(s, o, d, missed, p, q, refine)),
                        ("partial", div, dual.partial(s, o, d, missed, p, q, refine)),
                    ]
                    if not missed and d[0] >= 2:
                        tests.append(
                            (
                                "centered",
                                lcm(*range(1, d[0] + 1)),
                                dual.centered(s, blocks, o, d, p, q, refine),
                            )
                        )
                    for mode, factor, (keys, mat) in tests:
                        actual, unit = direct(
                            data, orders, o, d, missed, p, q, refine, keys, mode
                        )
                        for i, row in enumerate(mat):
                            for j, form in enumerate(row):
                                left = (
                                    sum(values[z] * w for z, w in form.items()) * unit
                                )
                                right = factor * actual[i][j] * values[0]
                                assert left == right, (
                                    mode,
                                    o,
                                    d,
                                    missed,
                                    p,
                                    refine,
                                    i,
                                    j,
                                    left,
                                    right,
                                )
                        count += 1
                        entries += len(mat) ** 2
    print(sizes, count, "matrices,", entries, "entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for example in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*example())
