"""Exact check of signed fourth moments on H33 and labelled complex data.

The latter have an indefinite Hermitian form. They test the moment
identities, not the ten-event degree cuts or cap inequalities.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import h33, psd_rank
from audit_minimum import CONTEXTS, ONE, E, I, R, averages, cells, problem
from coupled import apply, pair_names


def check(C, real, imag, encoded=False):
    """The event Gram is (real+i imag)/D. Its diagonal gives masses."""
    m = [row[i] for i, row in enumerate(real)]
    scale = sum(m[i] for i in C[0])
    N = sum(len(A) for A in C)
    p = [F(x, scale) for x in m]

    def product(i, j, X):
        # <f_i,Pi_X f_j> in units of 1/scale.
        x = y = 0
        for z in X:
            x += F(real[i][z] * real[z][j] - imag[i][z] * imag[z][j], m[z])
            y += F(real[i][z] * imag[z][j] + imag[i][z] * real[z][j], m[z])
        return x, y

    def norm(i, j, v):
        return F(v[0] ** 2 + v[1] ** 2, m[i] * m[j])

    if encoded:
        s = problem()
        start = len(s.blocks)
        eq0 = len(s.eq)
        apply(s, dim=False, local=False)
        gram, _, freq, energy, _, _ = averages(s)
        vals = {0: 1}
        for key, row in s.pairs.items():
            vals[next(iter(row.r))] = F(freq[key], ONE)
            for i, a in enumerate(row.g):
                for j, x in enumerate(a):
                    if x:
                        ((k, coeff),) = x.items()
                        vals[k] = F(gram[key, i, j], ONE * coeff)
            if row.edges:
                vals[next(iter(s.energy[row.counts]))] = F(energy[row.counts], ONE)
    D = Q = W = J = L = 0
    data = Counter()
    for A, B, Z in permutations(C):

        def degree(i, X, Y):
            return len(E[i].intersection(X)), len(E[i].intersection(Y))

        for i in A:
            q = F(product(i, i, B)[0], m[i])
            h = F(product(i, i, Z)[0], m[i])
            Q += q
            if encoded:
                d = degree(i, B, Z)
                data["d19", "half_second", d] += (10 * p[i]) ** 2 / 120
                data["four", "diag", d] += q * q / 60
                data["four", "diag_mix", d] += q * h / 60
            for j in B:
                W += norm(i, j, product(i, j, Z))
                if encoded and j in E[i] and d <= degree(j, A, Z):
                    pair = tuple(sorted((d, degree(j, A, Z))))
                    data["d19", "half_product", pair] += 100 * p[i] * p[j] / 1200
                    data["d19", "square", pair] += norm(i, j, (real[i][j], imag[i][j])) / 600
                if encoded and j not in E[i] and d <= degree(j, A, Z):
                    T = cells((A, B, Z), i, j)
                    counts = tuple(tuple(len(T[k, r]) for r in (1, 2, 3)) for k in range(3))
                    label, _ = pair_names(s.pairs[(0, 1), (), counts], 1)
                    data["four", "product", (1, label)] += 100 * p[i] * p[j] / 1200
                    data["four", "norm", (1, label), 0] += norm(i, j, product(i, j, Z)) / 600
            for j in A:
                x, y = product(i, j, B)
                a, b = product(i, j, Z)
                ref = (int(i == j) * m[i] + 3 * p[i] * m[j]) / 4
                D += norm(i, j, (x - ref, y))
                plus = norm(i, j, (x + a - 2 * ref, y + b))
                minus = norm(i, j, (x - a, y - b))
                J += plus / 2
                L += minus / 2
                if encoded and i != j:
                    T = cells((A, B, Z), i, j)
                    counts = tuple(tuple(len(T[k, r]) for r in (1, 2, 3)) for k in range(3))
                    row = s.pairs[(0, 0), (), counts]
                    label, swap = pair_names(row, 0)
                    if d > row.degree(1) or swap:
                        continue
                    key = (0, label)
                    data["four", "product", key] += 100 * p[i] * p[j] / 1080
                    data["four", "norm", key, 0] += norm(i, j, (x, y)) / 540
                    data["four", "norm", key, 1] += norm(i, j, (a, b)) / 540
                    data["four", "mix", key] += (x * a + y * b) / (m[i] * m[j] * 540)
    assert D == W + L - Q / 2 + F(N - 27, 8)
    assert 2 * D == J + L
    if not encoded:
        print("H33 D C Q J L", D, W, Q, J, L)
        return
    for label, x in zip("DCQ", (D, W, Q)):
        data["four", "sum", label] = x / 32
    for name, idx in s.ids.items():
        if name[0] in ("four", "d19"):
            vals[idx] = data[name]

    def val(row):
        return sum(c * vals[k] for k, c in row.items())

    for i, eq in enumerate(s.eq[eq0:]):
        assert not val(eq), (i, val(eq))
    for block in s.blocks[start:]:
        g = [[val(x) for x in row] for row in block]
        den = lcm(*(x.denominator for row in g for x in row))
        psd_rank([[int(den * x) for x in row] for row in g])
    print("complex identities", len(s.blocks) - start, "moment blocks verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    sizes, G = h33()
    C = tuple(tuple(range(sum(sizes[:i]), sum(sizes[: i + 1]))) for i in range(3))
    check(C, G, [[0] * len(G) for _ in G])
    check(CONTEXTS, R, I, encoded=True)
