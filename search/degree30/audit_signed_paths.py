"""Exact controls for spectral sign pair measurements in H33 and its refinement."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import h33, psd_rank, refined_h33
from model import System

from signed_paths import build, measures


def audit(sizes, G):
    n = len(G)
    m = [G[i][i] for i in range(n)]
    D = sum(m[: sizes[0]])
    contexts = [list(range(sum(sizes[:k]), sum(sizes[: k + 1]))) for k in range(3)]
    p = [F(v, D) for v in m]
    P = [[p[i] * m[j] for j in range(n)] for i in range(n)]
    Y = [[[G[i][j] - P[i][j] for j in range(n)] for i in range(n)]]
    for k in range(3):
        X = Y[-1]
        Y.append(
            [
                [
                    2 * sum(X[i][a] * G[a][j] / m[a] for a in range(n) if G[a][j]) - 3 * X[i][j]
                    for j in range(n)
                ]
                for i in range(n)
            ]
        )
    assert Y[3] == Y[1]
    # The only reduced eigenvalues are 0,1,-1. Assign zero to +.
    # Group any negative eigenvalue as marked in the refinement.
    marked = sizes[1] > 12
    atoms = [(0, 0, 0), (0, 1, 1), (2 if marked else 1, 2 if marked else 1, -1)]

    def basis(i, j):
        a, b, c = (X[i][j] for X in Y[:3])
        return (a - c, (c + b) / 2, (c - b) / 2)

    def scale(a, j):
        return (3 if a == 2 else 2) ** j

    answers = Counter()
    for ell, (a, x, v) in enumerate(atoms):
        rank = sum(basis(i, i)[ell] / m[i] for i in range(n))
        for k in range(7):
            answers["four", "frame", "u", a, k] += rank * x**k / (18 * scale(a, k))
        for h, (b, y, w) in enumerate(atoms):
            if a > b:
                continue
            t = sum(
                basis(i, j)[ell] * basis(i, j)[h] / (m[i] * m[j])
                for X in contexts
                for i in X
                for j in X
            )
            if ell == h:
                t -= rank * (3 + v) ** 2 / 12
            for i in range(5):
                for j in range(5 - i):
                    if a == b and i > j:
                        continue
                    answers["four", "frame", "k", a, b, i, j] += (
                        t * x**i * y**j / (27 * scale(a, i) * scale(b, j))
                    )
    target = defaultdict(Counter)
    truth = defaultdict(Counter)
    prob = Counter()
    dm = Counter()
    eta = F(1, 2 * n)
    for A, B, C in permutations(contexts):
        for i in A:
            d = tuple(sum(bool(G[i][j]) for j in Z) for Z in (B, C))
            prob[d] += eta * p[i]
            w = sum(1 - 9 * p[j] for j in B if G[i][j])
            for ell, (a, x, v) in enumerate(atoms):
                for k in range(6):
                    if d <= d[::-1]:
                        answers["four", "frame", "v", d, a, k] += (
                            eta * basis(i, i)[ell] * x**k / (m[i] * scale(a, k))
                        )
                for k in range(3):
                    for h in range(2):
                        val = eta * basis(i, i)[ell] * (-1 if h and v < 0 else 1) * v**k / m[i]
                        target[d][0, h, k] += val * (len(A) - 9)
                        target[d][1, h, k] += val * (len(B) - 9)
                        if h:
                            answers["four", "sgn_weight", d, k] += val * w
                        else:
                            dm[d, k] += val * w
            for j in [i] + B:
                label = "diag" if i == j else ("edge" if G[i][j] else "rest")
                if label == "diag" and d > d[::-1]:
                    continue
                a, b, c = (X[i][j] for X in Y[:3])
                cols = (P[i][j], b, c, a + b - c, c, b)
                for r, z in enumerate(cols):
                    for t, u in enumerate(cols):
                        value = eta * z * u / (m[i] * m[j])
                        if max(r, t) < 3:
                            truth[d, label][r, t] += value
                        elif r <= t:
                            answers["four", "sgn_pair", d, label, r, t] += value
    s = System()

    def form(x):
        return 100 * x * s.one

    def block(d, kind):
        return [[form(truth[d, kind][i, j]) for j in range(3)] for i in range(3)]

    data = {
        d: (
            form(prob[d]),
            block(min(d, d[::-1]), "diag"),
            block(d, "edge"),
            block(d, "rest"),
            [form(dm[d, k]) for k in range(3)],
        )
        for d in prob
    }
    targettot = {
        d: [[[form(target[d][a, h, k]) for k in range(3)] for h in range(2)] for a in range(2)]
        for d in prob
    }
    R, K = measures(s, data, not marked)
    build(s, data, R, K, target_totals=targettot, n=n)
    vals = {0: F(1)}
    for key, i in s.ids.items():
        if i:
            vals[i] = answers[key]

    def val(row):
        return sum(c * vals[i] for i, c in row.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for f in s.pos:
        assert val(f) >= 0
    for i, g in enumerate(s.blocks):
        M = [[val(x) for x in line] for line in g]
        den = lcm(*(x.denominator for line in M for x in line))
        try:
            psd_rank([[int(x * den) for x in line] for line in M])
        except AssertionError:
            print("failed block", i, M)
            raise
    print(sizes, "blocks", len(s.blocks), "eq", len(s.eq))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit(*h33())
    audit(*refined_h33())
