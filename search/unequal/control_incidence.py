"""Rebuild incidence Grams from H33 event vectors and check every entry."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations

import joint_incidence
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    refined_h33,
    second_projections,
)
from control_joint import assignment_joint_density, verify
from joint_density import cap
from unequal import build


def mul(c, v):
    def scale(x):
        z, r = divmod(x * c.numerator, c.denominator)
        assert not r
        return z

    return [(i, scale(x), scale(y)) for i, x, y in v]


def direct(data, s):
    from audit_twice import Geometry

    G, E, Ctx = data.G, data.E, data.C
    D = G[-1][-1]
    geo = Geometry(G, [[0] * len(G) for _ in G], E, Ctx, data.one)
    # Enough factors for four projections and the state coefficient.
    geo.L = (geo.L * D) ** 2
    P, vec = geo.project, geo.vector
    unit = D * geo.L**4
    truth = defaultdict(Counter)
    state = vec([data.state])

    def dot(u, v):
        return F(geo.inner(u, v), unit)

    def J(u):
        return mul(dot(state, u), state)

    def S(u):
        return mul(2, [x for side in Ctx for x in P(u, side)]) + mul(-3, u + J(u))

    def record(name, cols, weight):
        for a, x in enumerate(cols):
            for b in range(a + 1):
                truth[name][a, b] += weight * dot(x, cols[b])

    names = {}
    for o, view in s.views.items():
        for p in view.rows(0):
            k = o, p.degree()
            names.setdefault(k, {})[tuple(n[2] for n in p.counts[1:])] = None

    for A, B, C in permutations(Ctx):
        o = tuple(map(len, (A, B, C)))
        factor = F(100, len(s.aut) * len(A))
        for i in A:
            R, T = (E[i].intersection(Y) for Y in (B, C))
            d = len(R), len(T)
            p = F(G[i][i], D)
            key = o, d
            # Use f = sqrt(p) g throughout. Undo the weight in inner products.
            f = vec([i])
            a0 = mul(p, state)
            n, m = vec(R), vec(T)
            u, v = P(f, B), P(f, C)
            z, w = P(u, C), P(v, B)
            U, V = u + mul(-1, P(u, A)), v + mul(-1, P(v, A))
            q, q1 = dot(u, u) / p, dot(v, v) / p
            M, M1 = 10 * dot(n, n), 10 * dot(m, m)
            record(
                ("adj", *key),
                [mul(c, state) for c in (1, 10 * p, M, M1, q, q1)],
                factor / 100,
            )
            for j in R:
                h = len(E[j].intersection(A)), len(E[j].intersection(C))
                record(
                    ("edge", *key, h),
                    [P(x, [j]) for x in (f, a0, U, V, z)],
                    factor / (p * len(B)),
                )
            record(
                ("rem", *key),
                [
                    x + mul(-1, P(x, R | T))
                    for x in (f + mul(-1, u + v), a0, U, V, z, w)
                ],
                factor / p,
            )
            non = [P(x, set(B) - R) for x in (w, a0, U, V, z)]
            record(("non", *key), non, factor / p)
            record(
                ("out", *key),
                [x + mul(-1, P(x, B)) for x in (f, v, U, V, z)],
                factor / p,
            )
            mult = [x for j in set(B) - R for x in mul(p * len(E[j] & T), vec([j]))]
            record(("join", o), non + [mult], factor * len(A) / p)

            X = [f, n, m, u, v, P(n, C), P(m, B), z, w]
            Y = [P(x, A) for x in X]
            groups = defaultdict(list)
            for j in set(A) - {i}:
                groups[len(E[j] & R), len(E[j] & T)].append(j)
            record(("A", *key), Y + [vec(groups[k]) for k in names[key]], factor)
            record(("statefree", *key), [y + mul(-1, J(y)) for y in Y], factor)
            out = [x + mul(-1, y) for x, y in zip(X, Y)]
            record(("rest", *key), out[1:], factor)

            # Trace differences and the extra scalar on the second diagonal.
            aa, bb = cap(s.views[o], d)
            de = sum(1 - 9 * F(G[j][j], D) for j in R)
            record(
                ("context", *key),
                [x + mul(-1, J(x)) for x in (n, u)],
                (len(B) - 9) * factor,
            )
            record(("context", *key), [S(n), S(u)], -factor)
            record(("occupied", *key), [n, u], bb * de * factor)
            record(("occupied", *key), [S(n), S(u)], -bb * factor)
            truth["occupied", *key][1, 1] += factor * (aa - bb * 10 * p) * de * q / 10

            Z = [f, u, v, z, w]
            scale = factor * (aa - bb * 10 * p) / (10 * p)
            record(("capA", *key), [P(x, A) + mul(-1, J(x)) for x in Z], scale)
            record(("capO", *key), [x + mul(-1, P(x, A)) for x in Z[1:]], scale)
            for sign in (1, -1):
                x = out[1] + mul(sign, out[2])
                y = U + mul(sign, V)
                record(("sign", *key, sign), [x, mul(3, y)], factor)
                truth["sign", *key, sign][1, 1] += factor * (1 - 9 * p) * dot(y, y) / p
            record(("frame", *key), [out[1], out[2], f + mul(-1, a0), S(f)], factor)
    return truth


def assignment_incidence(s, data, values):
    truth = direct(data, s)
    names = {"inc_edge": "edge", "inc_nonedge": "non", "inc_A": "A"}
    for key, idx in s.ids.items():
        if key[0] in names:
            u, v = key[-2:]
            val = truth[names[key[0]], *key[1:-2]][v, u] / 100
            assert abs(val) <= 1
            q = val * values[0]
            assert q.denominator == 1, (key, q)
            values[idx] = int(q)
    return truth


def block_names(s):
    for o, d, h in s.incidence_edges:
        a, b, c = o
        if (o, d, h) <= ((b, a, c), h, d):
            yield "edge", o, d, h
    for o, d in s.incidence_G:
        a, b, c = o
        first = (o, d) <= ((a, c, b), d[::-1])
        if first:
            yield "adj", o, d
            yield "rem", o, d
        yield "non", o, d
        yield "out", o, d
        if first:
            for name in ("A", "statefree", "rest"):
                yield name, o, d
        yield "context", o, d
        yield "occupied", o, d
        if first:
            for name in ("capA", "capO"):
                yield name, o, d
            yield "sign", o, d, 1
            yield "sign", o, d, -1
            yield "frame", o, d
    for a, b, c in s.views:
        yield "join", (b, c, a)


def compare(s, values, start, truth):
    n = 0

    def ev(x):
        return sum(values[j] * c for j, c in x.items())

    for key, block in zip(block_names(s), s.blocks[start:], strict=True):
        target = truth[key]
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                a, b = max(i, j), min(i, j)
                value = F(ev(form), values[0])
                assert (a, b) in target
                assert value == target[a, b], (key, i, j, value, target[a, b])
                n += 1
    print(s.context_sizes, "incidence entries checked", n, flush=True)


def check(sizes, gram):
    import joint_density
    import joint_spectral
    from control_spectral import spectral_values

    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    values, _ = assignment(named, orders, s, second_projections(data, orders, s))
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    joint_density.apply(s)
    joint_spectral.apply(s)
    start = len(s.blocks)
    joint_incidence.apply(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s))
    truth = assignment_incidence(s, data, values)
    compare(s, values, start, truth)
    joint_spectral.pair_charge(s)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
