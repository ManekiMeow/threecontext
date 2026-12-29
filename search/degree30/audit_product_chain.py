"""Cross-check the product-layer equalities on a formal complex example.

The Hermitian form is indefinite. Only identities and the indicated scalar
Gram and counting constraints are tested. Start from the formal graph in
audit_minimum.py, make five edits to give a maximal
triangle-free extension with a low event, and recompute the Gaussian-integer
marks. Force an allowed edge to have zero overlap. Restrict the model
to the profiles that actually occur. Run with assertions enabled.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import lcm

import audit_minimum as fixture
import whole
from audit_minimum import CONTEXTS as CONTEXT, MASS, ONE
from audit_h33 import psd_rank
from audit_twice import Geometry
from model import Form


def make_graph():
    edges = fixture.graph()
    edges[0].remove(11)
    edges[11].remove(0)
    for i, j in [(11, 28), (9, 29), (12, 25), (15, 22)]:
        edges[i].add(j)
        edges[j].add(i)
    for X, Y, Z in permutations(CONTEXT):
        assert all(not edges[i].intersection(X) for i in X)
        assert all(bool(edges[i] & edges[j]) != (j in edges[i]) for i in X for j in Y)
    return edges


def configure():
    fixture.E = make_graph()
    fixture.R, fixture.I = fixture.trial()
    # Transfer the whole complex mark at (0,12) around a four-cycle.
    # This preserves the state sums at both endpoints of each changed edge.
    for matrix, sign in ((fixture.R, 1), (fixture.I, -1)):
        z = matrix[0][12]
        for i, j, a in [(0, 12, -1), (2, 12, 1), (2, 13, -1), (0, 13, 1)]:
            assert j in fixture.E[i]
            matrix[i][j] += a * z
            matrix[j][i] += sign * a * z
    assert fixture.R[0][12] == fixture.I[0][12] == 0
    keys, degrees = set(), set()
    for X, Y, Z in permutations(CONTEXT):
        for i in X:
            degrees.add(degree(i, Y, Z))
            for dest, T in enumerate((X, Y)):
                for j in T:
                    if j == i:
                        continue
                    cells = fixture.cells((X, Y, Z), i, j)
                    n = tuple(tuple(len(cells[a, m]) for m in (1, 2, 3)) for a in range(3))
                    edge = ((0, 1),) if j in fixture.E[i] else ()
                    keys.add(((0, dest), edge, n))
    assert degrees <= set(whole.DEGREES)
    fixture.DEGREES = sorted(degrees)
    return keys


def degree(i, Y, Z):
    return tuple(len(fixture.E[i].intersection(G)) for G in (Y, Z))


def system():
    keys = configure()

    class Sample(whole.Whole):
        def build(self):
            super().build(fixture.DEGREES)
            assert set(self.pairs) == keys

        def profile(self, c, edges, counts):
            if (c, edges, counts) not in keys:
                return Form(), [[Form()] * 3] * 3, []
            return super().profile(c, edges, counts)

    base = whole.Whole
    try:
        whole.Whole = Sample
        return whole.problem(products=True, dimension19=True)
    finally:
        whole.Whole = base


def profile_marks(s):
    g, _, freq, energy, _, _ = fixture.averages(s)
    values = {}

    def set_value(i, v):
        assert values.setdefault(i, F(v, ONE)) == F(v, ONE)

    fixture.moments(s, set_value)
    for key, p in s.pairs.items():
        set_value(next(iter(p.r)), freq[key])
        for i, row in enumerate(p.g):
            for j, t in enumerate(row):
                x = g[key, i, j]
                if not t:
                    assert not x
                else:
                    ((a, b),) = t.items()
                    assert x % b == 0
                    set_value(a, x // b)
        if p.edges:
            set_value(next(iter(s.energy[p.counts])), energy[p.counts])
    return values


def budget(data, X, Y, Z):
    E = fixture.E
    marks = {}
    for i in X:

        def one(side, i=i):
            n = E[i].intersection(side)
            if len(n) > 2:
                return 0
            assert len(n) == 2
            return 1 + any(i != j and len(E[j].intersection(side)) == 2 and n & E[j] for j in X)

        marks[i] = one(Y), one(Z)
    sig = tuple(sorted(m for m in marks.values() if m != (0, 0)))
    data["budget", sig, ()] += F(1, 6)
    counts = Counter(marks.values())
    for i, mark in marks.items():
        data["budget", sig, mark] += F(1000 - 9 * MASS[i], 6000 * counts[mark])


def cls(d):
    if d[1] <= 2:
        return 0
    if d[0] <= 2:
        return 1
    if d == (3, 3):
        return 2
    return 3 if d[1] >= 4 else 4


def wedge(d):
    if d[0] <= 2:
        return 0
    if d[1] <= 2:
        return 1
    if d == (3, 3):
        return 2
    return 3 if d[0] == 3 else 4


def integer_counts(data, d, i, X, Y, Z):
    a = Counter(cls(degree(j, Z, X)) for j in Y if j in fixture.E[i])
    b = Counter(cls(degree(j, Y, X)) for j in Z if j in fixture.E[i])
    t = F(MASS[i], 100)
    for deficit, weight in [(False, t), (True, 10 - 9 * t)]:
        for cross, other in [(False, a), (True, b)]:
            for j, k in product(a, other):
                key = (d, j, k)
                data["four", "countmat", deficit, cross, key] += (
                    weight * a[j] * other[k] / (60 * 64)
                )


def direct(s):
    """Sum unnormalized degree and path moments over the labelled data.

    Use the state-weighted vectors f_i, with Hermitian Gram in thousandths.
    The vector coefficients have denominator L. A projected column at root i
    corresponds to the unit event g_i after dividing by sqrt(MASS[i]/1000).
    Keep the oriented labels separate, including all their reflected copies.
    The model only requests one representative of each orbit.
    """
    E, R, I = fixture.E, fixture.R, fixture.I
    data = Counter()
    geo = Geometry(R, I, E, CONTEXT, ONE)
    geo.L = lcm(1000, *MASS) ** 3
    L = geo.L**2
    words = {key[3] for key in s.ids if key[:2] == ("four", "word")}

    def product_at(j, v):
        a = sum(x * R[j][k] - y * I[j][k] for k, x, y in v)
        b = sum(x * I[j][k] + y * R[j][k] for k, x, y in v)
        return a, b

    def add(x, y):
        return x[0] + y[0], x[1] + y[1]

    def dot(x, y):
        return x[0] * y[0] + x[1] * y[1]

    def norm(x):
        return dot(x, x)

    def minus(v):
        return [(k, -x, -y) for k, x, y in v]

    for X, Y, Z in permutations(CONTEXT):
        budget(data, X, Y, Z)
        names = {"a": X, "b": Y, "c": Z}
        for i in X:
            d = degree(i, Y, Z)
            t = F(MASS[i], 100)
            integer_counts(data, d, i, X, Y, Z)

            @lru_cache(None)
            def col(w, i=i, names=names):
                return geo.vector([i]) if not w else geo.project(col(w[1:]), names[w[0]])

            def gram(left, right, i=i):
                return F(geo.inner(left, right), MASS[i] * L**2)

            unit, u, v, z, w, au, av = (col(W) for W in ("", "b", "c", "cb", "bc", "ab", "ac"))
            q, q1 = gram(u, u), gram(v, v)
            state = [(j, L * MASS[i] // 1000, 0) for j in X]
            for W in words:
                data["four", "word", d, W] += gram(unit, col(W)) / 60
            M, N = (geo.vector(E[i].intersection(T)) for T in (Y, Z))
            m, n = (F(sum(MASS[j] for j in E[i].intersection(T)), 100) for T in (Y, Z))
            V = [unit, M, N, u, v, geo.project(M, Z), geo.project(N, Y), z, w]
            for a in range(1, 9):
                for b in range(a, 9):
                    if ("twice", d, (a, b)) in s.ids:
                        data["twice", d, (a, b)] += t * gram(V[a], V[b]) / 60
            data["d19", "half_second", d] += t * t / 120
            data["four", "diag", d] += q * q / 60
            data["four", "diag_mix", d] += q * q1 / 60
            data["four", "C", d] += gram(z, z) / 60
            data["four", "X", d] += gram(z, w) / 60
            data["four", "mass2", d] += m * m / (60 * 64)
            data["four", "mass_mix", d] += m * n / (60 * 64)
            data["four", "qm", d, 1] += m * q / (60 * 8)
            data["four", "qm", d, 0] += n * q / (60 * 8)
            data["four", "comm_uz", d] += gram(au, z) / 60
            data["four", "comm_uw", d] += gram(au, w) / 60
            data["four", "sum", "Q"] += q / 32
            data["four", "sum", "C"] += gram(z, z) / 32
            data["four", "sum", "D"] += (gram(au, au) - q / 2 + F(1, 160)) / 32
            data["four", "fifth"] += gram(z, w) / 64

            def wedge_sums(T, U, i=i, X=X):
                sums = Counter()
                for j in E[i].intersection(T):
                    a = wedge(degree(j, X, U))
                    sums[a] += F(norm((R[j][i], I[j][i])), MASS[i] * MASS[j])
                return sums

            left, right = wedge_sums(Y, Z), wedge_sums(Z, Y)
            for kind, other in [("intra", left), ("inter", right)]:
                for a, b in product(left, other):
                    data["four", kind, d, a, b] += left[a] * other[b] / 60

            for dest, T in enumerate((X, Y)):
                for j in T:
                    if i == j:
                        continue
                    e = degree(j, X if dest else Y, Z)
                    den = MASS[i] * MASS[j] * L**2
                    t1 = F(MASS[j], 100)
                    pairmass = t * t1
                    total_pairs = 60 * (9 + dest)
                    rows = [unit, state, u + minus(au), v + minus(av), z]
                    common = E[i] & E[j]
                    c = tuple(len(common.intersection(U)) for U in ((Z,) if dest else (Y, Z)))
                    if dest:
                        entries = [product_at(j, v0) for v0 in rows]
                        for a in range(5):
                            for b in range(max(a, 2), 5):
                                value = F(dot(entries[a], entries[b]), 60 * den)
                                if j in E[i]:
                                    data["four", "edge_comm", d, e, a, b] += value
                                else:
                                    data["four", "nonedge_comm", d, a, b] += value
                    if j in E[i]:
                        assert dest
                        sij = F(norm((R[i][j], I[i][j])), MASS[i] * MASS[j])
                        key = d, e
                        data["d19", "square", key] += sij / 600
                        data["d19", "half_product", key] += pairmass / 1200
                        data["four", "edge2", d, e] += t * t / 1200
                        data["four", "edge4", key] += sij * sij / 600
                        data["four", "marked_energy", key] += sij * pairmass / 1200
                        continue
                    key = dest, ((d, e), c)
                    x, y = product_at(j, v if dest else u), product_at(j, v)
                    data["four", "product", key] += pairmass / (2 * total_pairs)
                    data["four", "norm", key, 0] += F(norm(x), den * total_pairs)
                    if not dest:
                        H = add(product_at(j, z), product_at(j, w))
                        H = (4 * H[0] - 9 * MASS[i] * MASS[j] * L // 1000, 4 * H[1])
                        data["four", "norm", key, 1] += F(norm(y), den * total_pairs)
                        data["four", "mix", key] += F(dot(x, y), den * total_pairs)
                        data["four", "path_mix", key, 0] += F(dot(x, H), den * total_pairs)
                        data["four", "path_mix", key, 1] += F(dot(y, H), den * total_pairs)
                        data["four", "path_norm", key] += F(norm(H), den * total_pairs)
                    else:
                        labels = tuple(sorted(tuple(min(4, k) for k in D) for D in (d, e)))
                        name = (labels, c[0])
                        for l in common:
                            r = add((R[i][l], I[i][l]), (R[j][l], I[j][l]))
                            for b, value in enumerate((norm(r), MASS[l] * r[0], MASS[l] ** 2)):
                                data["four", "pathcov", 1, name, b] += F(value, 60 * 100 * 10000)
                    h = (0, e[1]) if dest else e
                    key = h, c, tuple(3 + (k > 3) for k in d)
                    sx, sy = product_at(j, N if dest else M), product_at(j, N)
                    den = total_pairs * 1000 * MASS[j] * L**2
                    data["four", "swap", dest, key, "norm"] += F(norm(sx), den)
                    if not dest:
                        data["four", "swap", dest, key, "mix"] += F(dot(sx, sy), den)
    return data


def psd(block):
    den = lcm(*(x.denominator for row in block for x in row))
    psd_rank([[int(x * den) for x in row] for row in block])


def spectral_cuts(s):
    """Under rank two the trace-only inequalities are affine in D.

    All values in this portion come from the spectral assumption, independently
    of the example used to instantiate the remaining sparse moment tables.
    """
    D, C, Q = [s.ids["four", "sum", k] for k in "DCQ"]
    X = s.ids["four", "fifth"]
    for d in [F(0), F(68749, 50000)]:
        data = {0: F(1), D: d / 32, C: (F(155, 8) - d) / 64, Q: F(20, 32), X: F(9, 128)}

        def trace(f):
            return all(i in data for i, a in f.items() if a)

        def evaluate(f):
            return sum(a * data[i] for i, a in f.items() if a)

        n = m = 0
        for f in s.pos:
            if trace(f) and any(f.get(i, 0) for i in [D, C, Q, X]):
                assert evaluate(f) >= 0
                n += 1
        for block in s.blocks:
            if all(trace(f) for row in block for f in row):
                psd([[evaluate(f) for f in row] for row in block])
                m += 1
        assert (n, m) == (19, 9)
        print(f"Trace-only tests at D={d}: {n} inequalities and {m} Gram blocks")


def exercise():
    s = system()
    vals = profile_marks(s)
    data = direct(s)
    for key, i in s.ids.items():
        if i not in vals:
            assert (
                key in data
                or key[0] == "budget"
                or key[:2] in (("four", "countmat"), ("four", "inter"), ("four", "intra"))
            ), key
            vals[i] = data[key]
    assert len(vals) == len(s.ids)
    keys = {i: k for k, i in s.ids.items()}

    def val(row):
        return sum(k * vals[i] for i, k in row.items())

    def tags(f):
        return {keys[i][1] for i, a in f.items() if a and keys[i][0] == "four"}

    n = m = 0
    for j, row in enumerate(s.eq):
        assert val(row) == 0, ("eq", j, val(row))
    # These hold for the chosen positive masses and complex edge marks
    # regardless of positivity of the full Hermitian form.
    for j, f in enumerate(s.pos):
        if tags(f) & {"swap", "countmat"}:
            assert val(f) >= 0, ("scalar", j, val(f))
            n += 1
    for block in s.blocks:
        used = set().union(*(tags(f) for row in block for f in row))
        if used & {"countmat", "swap", "edge2", "intra", "mass2", "pathcov", "path_norm"}:
            psd([[val(f) for f in row] for row in block])
            m += 1
    print(
        f"Formal complex test: {len(s.pairs)} profiles, {len(s.ids)} entries, "
        f"{len(s.eq)} equations, {n} inequalities and {m} scalar Gram blocks"
    )
    spectral_cuts(s)


def check():
    saved = fixture.E, fixture.DEGREES, fixture.R, fixture.I
    try:
        exercise()
    finally:
        fixture.E, fixture.DEGREES, fixture.R, fixture.I = saved


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
