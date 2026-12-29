"""Direct column and product checks on the (10,10,11) formal complex input.

Run python -B -S review_joint_columns.py. Uses the actual model assemblers.
For an indefinite form, the identities still have to hold. The coordinates
are never fed to an optimizer or used as evidence of a feasible example.
"""

import operator
from collections import defaultdict
from functools import lru_cache, reduce
from itertools import combinations, product
from math import lcm

import joint_five
import joint_harmonic
import joint_population
import joint_rectangle_cov
import joint_rectangles
import joint_simplex
import joint_simplex_energy
import joint_simplex_two
import joint_tensor
import joint_terminal
import joint_terminal_projection
from review_joint import (
    A,
    B,
    C,
    Check,
    N,
    P,
    Q,
    S,
    Vec,
    clip,
    degree,
    dot,
    f,
    ip,
    mul,
    orders,
    p,
    psi,
    sumf,
    z,
)


def gram(data, scale=1, fn=ip):
    return {(i, j): scale * fn(x, y) for i, x in data.items() for j, y in data.items()}


def accum(out, values, weight):
    for k, v in values.items():
        out[k] += v * weight


def real(t):
    return (t, 0)


def amplitude(i, j):
    a, b = dot(f[j], f[i])
    return 10 * a, 10 * b


def add(z, w, k=1):
    return z[0] + k * w[0], z[1] + k * w[1]


def classes(D):
    return {i: (x, degree(i, *(s for s in D if i not in s))) for x, h in enumerate(D) for i in h}


def local_columns(B, C, i):
    return [psi, f[i], sumf(N[i] & B), sumf(N[i] & C), P(B, f[i])]


@lru_cache(1024)
def contrasts(level, n, d, e, h):
    """Signed matching sum, independent of the closed formula."""
    U, V = set(range(d)), set(range(d - h, d + e - h))
    cuts = []
    for i, j in combinations(range(n), 2):
        sign = ((i in U) - (j in U)) * ((i in V) - (j in V))
        if sign:
            cuts.append(({i, j}, sign))
    total = 0
    for pairs in combinations(cuts, level):
        if len(set().union(*(s for s, w in pairs))) == 2 * level:
            total += (-1) ** sum(w < 0 for s, w in pairs)
    return total


def all_contrasts():
    count = 0
    for n in (9, 10, 11):
        for d, e in product(range(n + 1), repeat=2):
            for h in range(max(0, d + e - n), min(d, e) + 1):
                for level in (1, 2):
                    assert contrasts(level, n, d, e, h) == joint_harmonic.kernel(level, n, d, e, h)
                    count += 1
    return count


class Audit(Check):
    def compare(self, tag, labels, block, expected):
        assert len(labels) == len(block) == len(set(labels))
        for i, row in zip(labels, block, strict=True):
            for j, form in zip(labels, row, strict=True):
                self.check(tag, form, expected.get((i, j), 0))

    def population(self):
        gram_table, centre = joint_population.rows(self.s)
        classes1 = sorted({i for i, j in centre})
        labels = [None] + [(i, b) for i in classes1 for b in (0, 1)]
        first, second = defaultdict(Q), defaultdict(Q)
        for D in ((A, B, C), (B, A, C)):
            shape = classes(D)
            counts = {None: 1}
            vectors = {}
            for key in classes1:
                group = {i for i, h in shape.items() if h == key}
                counts[key, 0] = len(group)
                counts[key, 1] = sum(10 * p[i] for i in group)
                v = sumf(group)
                vectors[key] = v - P([31], v)
            accum(first, gram(counts, fn=lambda a, b: a * b), Q(1, 2))
            accum(second, gram(vectors, 100), Q(1, 2))
        for table, rows, expected in [(gram_table, labels, first), (centre, classes1, second)]:
            for i, j in product(rows, repeat=2):
                self.check("population", table[i, j], expected[i, j])
        # Counts of five-degree events in the fixture, grouped by the three directions.
        n = {
            "X": sum(5 in degree(i, A, B) for i in C),
            "Y": sum(len(N[i] & C) == 5 for i in A | B),
            "Z": sum(len(N[i] & (A | B)) == 5 for i in A | B),
        }
        assert min(n.values()) >= 1
        e = sum(len(N[i] & B) for i in A)
        old = self.s.eq, self.s.pos
        for fixed, edges in ((None, None), (n, e)):
            self.s.eq, self.s.pos = [], []
            joint_five.presence(self.s, "XYZ", fixed, edges)
            for form in self.s.eq:
                self.check("eq five", form, 0)
            for form in self.s.pos:
                assert self.val(form) >= 0
                self.tests["pos five"] += 1
        self.s.eq, self.s.pos = old

    def residual_columns(self):
        tables = defaultdict(lambda: defaultdict(Q))
        for o, physical in orders.items():
            for a, b, c in physical:
                for i, j in product(a, b):
                    hit = i in N[j]
                    data = [f[j], psi, sumf(N[i] & b), sumf(N[i] & c), f[i]][: 4 if hit else 5]
                    vectors = {k: x - P(N[j], x) for k, x in enumerate(data)}
                    accum(
                        tables[o, clip(degree(i, b, c)), hit],
                        gram(vectors),
                        Q(10, len(a) * len(physical)),
                    )
        assert tables.keys() == self.residual.keys()
        for key, block in self.residual.items():
            self.compare("residual", range(len(block)), block, tables[key])

    def terminals(self):
        for o, physical in orders.items():
            if o[0] > o[2]:
                continue
            table = defaultdict(Q)
            centred = defaultdict(Q)
            for a, b, c in physical:
                sums = defaultdict(Vec)
                for j in b:
                    count = defaultdict(int)
                    lines = defaultdict(Vec)
                    for i in (a | c) & N[j]:
                        x = int(i in c)
                        Y = a if x else c
                        d = degree(i, b, Y)
                        for k, u in enumerate(local_columns(b, Y, i)):
                            label = (x, d[0]), k
                            lines[label] += u - P([j], u)
                            sums[label] += u - P([j], u)
                    accum(centred, gram(lines), Q(10 * len(b), len(physical)))
                    for w in b - {j}:
                        count.clear()
                        count[2, degree(j, a, c), "z"] = 1
                        for i in (a | c) & N[w]:
                            x = int(i in c)
                            d = degree(i, b, a if x else c)
                            count[x, d, "w"] += 1
                            if j in N[i]:
                                count[x, d, "both"] += 1
                        accum(
                            table,
                            gram(count, fn=lambda x, y: x * y),
                            (10 - 90 * p[j]) / len(physical),
                        )
                accum(centred, gram(sums), Q(-10, len(physical)))
            self.compare("terminal", *joint_terminal.matrix(self.s, o), table)
            self.compare(
                "projected terminal",
                *joint_terminal_projection.matrix(self.s, o, "degree"),
                centred,
            )

    def harmonic(self):
        actual = joint_harmonic.apply(self.s)
        result = defaultdict(lambda: defaultdict(Q))
        for o, physical in orders.items():
            if o[0] > o[2]:
                continue
            for a, b, c in physical:
                for i, j in product(a | c, repeat=2):
                    x, y = int(i in c), int(j in c)
                    u, v = (a if x else c), (a if y else c)
                    d, e = degree(i, b, u), degree(j, b, v)
                    common = N[i] & N[j] & b
                    L = local_columns(b, u, i)
                    R = local_columns(b, v, j)
                    raw, marked = {}, defaultdict(Q)
                    for k, l in product(range(5), repeat=2):
                        raw[k, l] = ip(L[k], R[l])
                        for r in common:
                            marked[k, l] += ip(P([r], L[k]), P([r], R[l]))
                    mass = {
                        (k, l): g * h
                        for k, g in enumerate((1, 10 * p[i]))
                        for l, h in enumerate((1, 10 * p[j]))
                    }

                    def put(kind, level, extra, w, M, o=o, x=x, d=d, y=y, e=e, physical=physical):
                        table = result[o, (kind, level, extra), x if extra else None]
                        for (k, l), q in M.items():
                            table[((x, d[0]), k), ((y, e[0]), l)] += Q(10 * w, len(physical)) * q

                    for level in (1, 2):
                        w = contrasts(level, len(b), d[0], e[0], len(common))
                        put("vector", level, 0, w, raw)
                        put("mass", level, 0, w, mass)
                        if common:
                            weight = contrasts(
                                level, len(b) - 1, d[0] - 1, e[0] - 1, len(common) - 1
                            )
                            put(
                                "endpoint",
                                level,
                                0,
                                weight,
                                {k: v for k, v in marked.items() if max(k) < 2},
                            )
                            put(
                                "residual",
                                level,
                                0,
                                weight,
                                {k: len(common) * v - marked[k] for k, v in raw.items()},
                            )
                        if x == y and level == 1:
                            weight = w * contrasts(1, len(u), d[1], e[1], len(N[i] & N[j] & u))
                            put("vector", 1, 1, weight, raw)
                            put("mass", 1, 1, weight, mass)
        assert actual.keys() == result.keys()
        for key, (labels, block) in actual.items():
            self.compare("harmonic", labels, block, result[key])

    def rectangles(self):
        split = defaultdict(Q)
        joint_rectangles.split(self.s)
        for (o, d), observations in self.roots.items():
            val = sum(
                10 * p[j] * amplitude(i, j)[0] for _, b, _, i in observations for j in N[i] & b
            )
            self.put(self.s.var("rect_mix", o, d), val / (o[0] * len(orders[o])))
        for o, physical in orders.items():
            deg = sorted(d for k, d in self.roots if k == o)
            for cross in (0, 1):
                old = defaultdict(lambda: defaultdict(Q))
                expected = defaultdict(lambda: defaultdict(Q))
                for a, b, c in physical:
                    Y = c if cross else b
                    for i in a:
                        d = degree(i, b, c)
                        for j in b & N[i]:
                            for w in (Y & N[i]) - {j}:
                                shapes = (b, c, a) if cross else (b, a, c)
                                n = tuple(
                                    (
                                        len(T & (N[j] - N[w])),
                                        len(T & (N[w] - N[j])),
                                        len(T & N[j] & N[w]),
                                    )
                                    for T in shapes
                                )
                                # z,w always nonadjacent. Thus neither mark lies in these cells.
                                t = int(d[cross] >= 4)
                                split[o, cross, n, t] += (10 - 90 * p[j]) / (
                                    len(physical) * len(a) * len(b) * (len(Y) - (1 - cross))
                                )
                                if cross and o[1] > o[2]:
                                    continue
                                terms = []
                                for D in [a] if cross else [a, c]:
                                    terms.append(
                                        [
                                            len((D - {i}) & (N[j] - N[w])),
                                            len((D - {i}) & (N[w] - N[j])),
                                            len((D - {i}) & N[j] & N[w]),
                                        ]
                                    )
                                counts = [int(d == e) for e in deg]
                                raw = counts + reduce(operator.iadd, terms, [])
                                for name, wt in [
                                    ("count", 1),
                                    ("i", 10 - 90 * p[i]),
                                    ("z", 10 - 90 * p[j]),
                                    ("w", 10 - 90 * p[w]),
                                ]:
                                    accum(
                                        old[name],
                                        gram(dict(enumerate(raw)), fn=lambda x, y: x * y),
                                        Q(wt, len(physical)),
                                    )
                                x, y = amplitude(i, j), amplitude(i, w)
                                for mode in ("all",) if cross else ("even", "odd"):
                                    vals = [real(1), real(10 * p[i])]
                                    if cross:
                                        vals += [real(10 * p[j]), real(10 * p[w]), x, y]
                                        tail = reduce(operator.iadd, terms, [])
                                    else:
                                        sign = 1 if mode == "even" else -1
                                        if sign == -1:
                                            vals = []
                                        vals += [real(10 * (p[j] + sign * p[w])), add(x, y, sign)]
                                        tail = []
                                        for h, k, both in terms:
                                            tail.append(h + sign * k)
                                            if sign == 1:
                                                tail.append(both)
                                    values = [
                                        v if d == e else real(0) for e in deg for v in vals
                                    ] + list(map(real, tail))
                                    sparse = {k: v for k, v in enumerate(values) if v != real(0)}
                                    accum(expected[mode], gram(sparse, fn=mul), Q(1, len(physical)))
                if not old:
                    continue
                for name in old:
                    joint_rectangles._panel(self.s, o, cross, name)
                    block = self.s.blocks[-1]
                    self.compare("rectangles", range(len(block)), block, old[name])
                start = len(self.s.blocks)
                joint_rectangle_cov._panel(self.s, o, cross, "joint")
                for mode, block in zip(expected, self.s.blocks[start:], strict=True):
                    self.compare("rectangle covariance", range(len(block)), block, expected[mode])
        for key in self.s.ids:
            if key[0] == "rect":
                _, scheme, weight, *lookup = key
                assert scheme == ((4,), False) and weight == "z"
                self.put(self.s.var(*key), split[tuple(lookup)])
        self.equations("rectangles")

    def tensor(self):
        actual = joint_tensor.apply(self.s, "four")
        expected = defaultdict(lambda: defaultdict(Q))
        # Sum real parts of K_ij conj(L_ij), omitting the two unit normalizations
        # until after multiplication so there are no square roots.
        for sides in ((A, B, C), (B, A, C)):
            labels = {i: (x, tuple(int(k >= 4) for k in d)) for i, (x, d) in classes(sides).items()}
            for i, j in product(labels, repeat=2):
                U, V = labels[i], labels[j]
                if U > V:
                    continue
                c, d = U[0], V[0]
                E = f[j] - P([31], f[j])
                F = E.scale(41)
                K = {("J", 0): real(p[i] * p[j]), ("T", 0): dot(f[i], E.scale(41 * (c == d) - 20))}
                for k, D in enumerate(sides):
                    h = P(D, E)
                    K["P", k] = dot(f[i], h)
                    K["Q", k] = dot(f[i], E - h)
                    F -= h.scale(20)
                K["F", 0] = dot(f[i], F)
                if c == d:
                    K["M", c] = dot(S[i], S[j])
                    K["N", c] = add(dot(f[i], E.scale(len(sides[c]) - 9)), K["M", c], -1)
                for key, (cols, _) in actual.items():
                    if U in cols and V in cols:
                        H, L = key
                        expected[key][U, V] += 50 * mul(K[H], K[L]) / (p[i] * p[j])
        for key, (labels, block) in actual.items():
            direct = expected[key]
            self.compare(
                "tensor",
                labels,
                block,
                {(x, y): direct[min(x, y), max(x, y)] for x, y in product(labels, repeat=2)},
            )

    def simplex(self):
        base = joint_simplex.apply(self.s)
        extra = joint_simplex_two.apply(self.s, base)
        start = len(self.s.pos)
        energy = joint_simplex_energy.apply(self.s, base, extra)
        amps = defaultdict(Q)
        seen = set()
        budgets = defaultdict(Q)
        for (o, d), observations in self.roots.items():
            n = len(orders[o]) * o[0]
            direct = defaultdict(lambda: defaultdict(Q))
            for a, b, c, i in observations:
                matrices, coords = at_root(a, b, c, i)
                for name, val in coords.items():
                    kind, *tag = name
                    amps[kind, o, d, *tag] += Q(val, n)
                for label, table in matrices.items():
                    accum(direct[label], table, Q(1, n))
                budgets[o, d] += (
                    10
                    * sum(
                        ip(P([j], f[i]), P([j], f[i]))
                        - ip(P(a, P([j], f[i])), P(a, P([j], f[i])))
                        - ip(P(c, P([j], f[i])), P(c, P([j], f[i])))
                        for j in N[i] & b
                    )
                    / n
                )
            for key in self.s.ids:
                if key[0] in ("simplex", "simplex_energy") and key[1:3] == (o, d):
                    self.put(self.s.var(*key), amps[key])
            for label, table in direct.items():
                stage, kind = label
                labels, block = (base, extra, energy)[stage][o, d, kind]
                self.compare(f"simplex {stage}", labels, block, table)
                seen.add((stage, o, d, kind))
        assert len(seen) == sum(map(len, [base, extra, energy]))
        self.equations("simplex")
        rows = iter(self.s.pos[start:])
        for o in self.s.views:
            for d in sorted(d for side, d in self.roots if side == o):
                self.check("energy slack", next(rows), budgets[o, d])
            den = lcm(*(len(N[j] & a) for a, b, _ in orders[o] for j in b))
            lo, hi = [Q(0)] * 3, [Q(0)] * 3
            for a, b, c in orders[o]:
                for j in b:
                    pa = ip(P(a, f[j]), f[j]) / p[j]
                    pc = ip(P(c, f[j]), f[j]) / p[j]
                    support = sum(p[i] * z(i, j) for i in N[j] & a)
                    for k, u in enumerate([pa, pc, 1 - pa - pc]):
                        lo[k] += 10 * den * u * (support - p[j] / len(N[j] & a))
                        hi[k] += 10 * u * (pa - 9 * support)
            for x, y in zip(lo, hi, strict=True):
                for val in (x, y):
                    self.check("energy slack", next(rows), val / len(orders[o]))
        assert next(rows, None) is None


def contrasts_gram(slots, m):
    """Use differences between pairs of slots instead of a simplex Gram formula."""
    out = defaultdict(Q)
    for i, j in combinations(range(m), 2):
        data = {k: v[i] - v[j] for k, v in slots.items() if v[i] != v[j]}
        accum(out, gram(data), 10 * lcm(*range(1, m + 1)))
    return out


def at_root(a, b, c, i):
    data = {}
    coords = {}
    x = f[i]
    S1 = sorted(N[i] & b)
    m = len(S1)
    R, T = sumf(S1), sumf(N[i] & c)
    V, W = P(b, x), P(c, x)
    L = [f[j] for j in S1]
    H = [P([j], x) for j in S1]
    J = [P([i], v) for v in L]
    groups = defaultdict(set)
    for t, D in enumerate((a - {i}, c)):
        for y in D:
            h = len(N[y] & set(S1))
            if h:
                groups[t, h].add(y)
    X, Y = {}, {}
    for (side, h), D in groups.items():
        X[side, h, 0] = sumf(D)
        X[side, h, 1] = P(D, R)
        Y[side, h, 0] = [sumf(N[j] & D).scale(1, h) for j in S1]
        Y[side, h, 1] = [P(D, v) for v in L]
        coords["simplex", side, h, "norm"] = 10 * ip(P(D, R), P(D, R))
        coords["simplex", side, h, "energy"] = 10 * sum(ip(v, v) for v in Y[side, h, 1])
        coords["simplex_energy", (side, h), "U"] = 10 * ip(V, P(D, R))
    for (side, h, u), v in X.items():
        if side:
            continue
        for (second, k, l), w in X.items():
            if second:
                val = 10 * ip(v, w)
                if h + k > m:
                    assert val == 0
                coords["simplex", h, k, u, l] = val
    for side, D in enumerate((a, c)):
        coords["simplex_energy", side, "Z"] = 10 * sum(ip(P(D, v), v) for v in H)

    # All ordinary columns, at the same root.
    ordinary = {0: psi, 1: x, 2: R, 3: T, 4: V, 5: W, **{k: v for k, v in X.items() if not k[2]}}
    paths = {0: psi - x, 2: R - x, **X}
    ext = {"T": T - x, **paths}
    pr = {
        "AT": P(a, T) - x,
        "ACS": P(a, P(c, R)),
        0: psi - x,
        **{k: v for k, v in X.items() if not k[0]},
    }
    data[0, "base"] = gram(ordinary, 10)
    data[0, "paths"] = gram(paths, 10)
    for tag, M, U in [("extended", ext, V), ("projected", pr, P(a, V))]:
        data[1, tag] = gram(M, 100)
        data[2, tag] = gram({"PBx": U, "x": x, **M}, 100)
    data[2, "C"] = gram({"CPBx": P(c, V), **{k: v for k, v in X.items() if k[0]}}, 100)

    # Keep one vector per neighbour and take literal differences in each Gram.
    residual = [u - v for u, v in zip(L, J, strict=True)]
    standard = {2: L, 4: H, **{k: v for k, v in Y.items() if not k[2] and k[1] < m}}
    spread = {2: residual, **{k: v for k, v in Y.items() if k[2] or k[1] < m}}
    data[0, "simplex"] = contrasts_gram(standard, m)
    data[0, "spread"] = contrasts_gram(spread, m)
    data[2, "coupled"] = contrasts_gram({"H": H, "J": J, **spread}, m)
    labelled = {"H": H, "J": J, 2: residual, "AH": [P(a, v) for v in H], "CH": [P(c, v) for v in H]}
    for name, s, k in [("A1", 0, 1), ("C0", 1, 0), ("C1", 1, 1)]:
        labelled[name] = [
            sum((v[j] for (t, h, k0), v in Y.items() if s == t and k0 == k), Vec())
            for j in range(m)
        ]
    data[2, "labels"] = contrasts_gram(labelled, m)

    # Weighted direct sum over neighbours and groups. Signs of the weights
    # are immaterial for this identity test on a formal Hermitian input.
    weights = defaultdict(Q)
    for j, u in zip(S1, H, strict=True):
        lambdas = {g: sum(z(j, y) for y in D) for g, D in groups.items()}
        lambdas["x"] = z(i, j)
        lambdas["rest"] = 1 - sum(lambdas.values())
        for g, v in lambdas.items():
            accum(weights, gram({"edge": u, g: f[j]}), 10 * m * v)
            if g != "rest":
                key = "simplex_energy", g, "D"
                coords[key] = coords.get(key, 0) + 10 * v * ip(u, f[j])
    data[2, "weighted"] = weights
    edges = defaultdict(Q)
    for j, k in combinations(S1, 2):
        v = {
            "z": real(z(i, j) - z(i, k)),
            "t": real(10 * (p[j] - p[k])),
            "X": add(amplitude(i, j), amplitude(i, k), -1),
        }
        accum(edges, gram(v, fn=mul), 1)
    data[2, "edges"] = edges
    return data, coords


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Audit()
    d.run()
    d.tests["kernel"] = all_contrasts()
    d.population()
    d.residual_columns()
    d.terminals()
    d.harmonic()
    d.tensor()
    d.rectangles()
    d.simplex()
    assert d.values.keys() == set(d.s.ids.values())
    print(len(d.values), "assigned,", dict(d.tests))


if __name__ == "__main__":
    run()
